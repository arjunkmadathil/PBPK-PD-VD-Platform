# ---------------------------------------------------------------------------
# Simcyp worker. This file is sourced inside a separate background R process
# (callr::r_bg) so the Simcyp engine never runs inside the Shiny process.
# It must be self-contained: no dependency on objects defined in the app.
#
# job = list(
#   type     = "info" | "simulate",
#   wksz     = absolute path to the .wksz workspace,
#   run_dir  = absolute path to the output folder for this job,
#   cfg      = APP_CONFIG,
#   spec     = list(...)            # only for type == "simulate"
# )
# Progress is written to <run_dir>/status.log; results to <run_dir>/*.rds.
# ---------------------------------------------------------------------------

simcyp_worker <- function(job) {
  dir.create(job$run_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(job$run_dir) # Initialise() writes a small .rd file to the working dir
  status_file <- file.path(job$run_dir, "status.log")
  status <- function(...) {
    cat(format(Sys.time(), "%H:%M:%S"), paste0(...), "\n", file = status_file, append = TRUE)
  }

  tryCatch({
    suppressWarnings(suppressMessages({
      library(Simcyp)
      library(RSQLite)
    }))
    status("Initialising Simcyp V", job$cfg$simcyp_version)
    ok <- Initialise(job$cfg$simcyp_system_dir, job$cfg$simcyp_version,
                     species = SpeciesID$Human, verbose = FALSE)
    if (!isTRUE(ok)) stop("Simcyp Initialise() failed - check licence and engine path.")

    status("Loading workspace")
    info_txt <- capture.output(ok <- SetWorkspace(job$wksz, verbose = TRUE))
    if (!isTRUE(ok)) stop("SetWorkspace() failed for ", job$wksz)

    if (job$type == "info") {
      res <- list(text = info_txt, values = read_workspace_values())
      saveRDS(res, file.path(job$run_dir, "wsinfo.rds"))
      status("DONE")
      return(invisible(TRUE))
    }

    # ---- apply the run specification --------------------------------------
    status("Applying settings")
    applied <- apply_spec(job$spec, job$cfg)
    write.csv(applied, file.path(job$run_dir, "applied_settings.csv"), row.names = FALSE)

    n_sub <- job$spec$n_trials * job$spec$n_per_trial
    db <- file.path(job$run_dir, "simulation.db")
    if (file.exists(db)) file.remove(db)

    status("SIMULATING ", n_sub, " subjects")
    t0 <- Sys.time()
    engine_msgs <- character()
    ok <- withCallingHandlers(Simulate(database = db), warning = function(w) {
      engine_msgs <<- c(engine_msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    sim_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (!isTRUE(ok) || !file.exists(db)) {
      eng <- grep("engine error|licen[cs]e", engine_msgs, value = TRUE, ignore.case = TRUE)
      detail <- if (length(eng)) sub("^.*Simcyp engine error:\\s*", "", eng[1]) else "see engine messages"
      hint <- if (any(grepl("licen[cs]e", engine_msgs, ignore.case = TRUE)))
        " Check that the Simcyp licence is available (licence server or network/VPN, free seats)." else ""
      stop("Simulate() did not complete: ", detail, ".", hint)
    }
    status("Simulation finished in ", round(sim_secs), " s")

    res <- extract_results(db, n_sub, status, no_booster = isTRUE(job$spec$no_booster))
    res$spec <- job$spec
    res$applied <- applied
    res$meta <- list(
      sim_secs = sim_secs, n_sub = n_sub, finished = Sys.time(),
      simcyp_r = as.character(packageVersion("Simcyp")),
      engine = job$cfg$simcyp_version, workspace = job$wksz
    )
    saveRDS(res, file.path(job$run_dir, "results.rds"))
    status("DONE")
    invisible(TRUE)
  }, error = function(e) {
    status("ERROR ", conditionMessage(e))
    writeLines(conditionMessage(e), file.path(job$run_dir, "error.txt"))
    invisible(FALSE)
  })
}

# ---- helpers ----------------------------------------------------------------

sim_get <- function(tag) GetParameter(tag, CategoryID$SimulationData, 0)
sim_set <- function(tag, value) SetParameter(tag, CategoryID$SimulationData, 0, value)
cmp_get <- function(tag, cmp) GetParameter(tag, CategoryID$Compound, cmp)
cmp_set <- function(tag, cmp, value) SetParameter(tag, CategoryID$Compound, cmp, value)

safe <- function(expr) tryCatch(expr, error = function(e) NA)

# Values shown in the app and used as defaults for the inputs.
read_workspace_values <- function() {
  S <- SimulationParameterID
  P <- CompoundParameterID
  sub <- CompoundID$Substrate
  inh <- CompoundID$Inhibitor1
  cmp_vals <- function(cmp) c(
    dose     = safe(cmp_get(P$Dose, cmp)),
    tau      = safe(cmp_get(P$Dose_Interval, cmp)),
    fu       = safe(cmp_get(P$Fu, cmp)),
    bp       = safe(cmp_get(P$bp, cmp)),
    logp     = safe(cmp_get(P$LogP, cmp)),
    ka       = safe(cmp_get(P$ka, cmp)),
    fa       = safe(cmp_get(P$Fa, cmp)),
    clr      = safe(cmp_get(P$CLRbase, cmp))
  )
  list(
    sim = c(
      n_total     = safe(sim_get(S$Pop)),
      n_trials    = safe(sim_get(S$Group)),
      n_per_trial = safe(sim_get(S$Mempgroup)),
      seed        = safe(sim_get(S$SeedVariable)),
      age_min     = safe(sim_get(S$Age_Min0)),
      age_max     = safe(sim_get(S$Age_Max0)),
      prop_female = safe(sim_get(S$ProbF0)),
      duration    = safe(sim_get(S$StudyDuration)),
      sub_ndoses  = safe(sim_get(S$CmpNumDoses0)),
      inh_ndoses  = safe(sim_get(S$CmpNumDoses1))
    ),
    sub = cmp_vals(sub),
    inh = cmp_vals(inh)
  )
}

# Apply the spec and return a table of requested vs engine-read-back values.
apply_spec <- function(spec, cfg) {
  S <- SimulationParameterID
  P <- CompoundParameterID
  sub <- CompoundID$Substrate
  inh <- CompoundID$Inhibitor1
  log <- list()
  rec <- function(name, ok, readback) {
    log[[length(log) + 1]] <<- data.frame(
      setting = name, set_ok = isTRUE(ok), engine_value = as.character(readback)
    )
  }

  if (!is.null(spec$population_file) && nzchar(spec$population_file)) {
    path <- file.path(cfg$simcyp_pop_dir, spec$population_file)
    ok <- LoadPopulation(1, path)
    rec("population_file", ok, spec$population_file)
  }

  n_total <- as.integer(spec$n_trials * spec$n_per_trial)
  ok <- sim_set(S$Pop, n_total);                         rec("n_total", ok, sim_get(S$Pop))
  ok <- sim_set(S$Group, as.integer(spec$n_trials));     rec("n_trials", ok, sim_get(S$Group))
  ok <- sim_set(S$Mempgroup, as.integer(spec$n_per_trial)); rec("n_per_trial", ok, sim_get(S$Mempgroup))
  ok <- sim_set(S$SeedVariable, as.integer(spec$seed));  rec("seed", ok, sim_get(S$SeedVariable))
  ok <- sim_set(S$Age_Min0, as.numeric(spec$age_min));   rec("age_min", ok, sim_get(S$Age_Min0))
  ok <- sim_set(S$Age_Max0, as.numeric(spec$age_max));   rec("age_max", ok, sim_get(S$Age_Max0))
  ok <- sim_set(S$ProbF0, as.numeric(spec$prop_female)); rec("prop_female", ok, sim_get(S$ProbF0))

  # Multiple dosing must be switched on explicitly: a workspace saved as "single dose"
  # ignores the number of doses otherwise. (Already on in the Paxlovid workspace.)
  multi <- function(i, n) {
    sw <- S[[paste0("CmpSingleOrMultiple", i)]]; ns <- S[[paste0("CmpNumDosesSwitch", i)]]
    if (n > 1) { sim_set(sw, 1L); sim_set(ns, TRUE) } else sim_set(sw, 0L)
  }
  multi(0, spec$sub_ndoses)
  ok <- cmp_set(P$Dose, sub, as.numeric(spec$sub_dose));         rec("antiviral_dose_mg", ok, cmp_get(P$Dose, sub))
  ok <- cmp_set(P$Dose_Interval, sub, as.numeric(spec$sub_tau)); rec("antiviral_tau_h", ok, cmp_get(P$Dose_Interval, sub))
  ok <- sim_set(S$CmpNumDoses0, as.integer(spec$sub_ndoses));    rec("antiviral_n_doses", ok, sim_get(S$CmpNumDoses0))
  if (!isTRUE(spec$no_booster)) {                                 # drugs without a booster leave Inhibitor 1 untouched
    multi(1, spec$inh_ndoses)
    ok <- cmp_set(P$Dose, inh, as.numeric(spec$inh_dose));         rec("booster_dose_mg", ok, cmp_get(P$Dose, inh))
    ok <- cmp_set(P$Dose_Interval, inh, as.numeric(spec$inh_tau)); rec("booster_tau_h", ok, cmp_get(P$Dose_Interval, inh))
    ok <- sim_set(S$CmpNumDoses1, as.integer(spec$inh_ndoses));    rec("booster_n_doses", ok, sim_get(S$CmpNumDoses1))
  }

  ok <- sim_set(S$StudyDuration, as.numeric(spec$duration)); rec("study_duration_h", ok, sim_get(S$StudyDuration))

  out <- do.call(rbind, log)
  if (!all(out$set_ok)) {
    bad <- paste(out$setting[!out$set_ok], collapse = ", ")
    stop("The engine rejected these settings: ", bad)
  }
  out
}

# Pull profiles, per-dose PK and demographics out of the Simcyp database.
extract_results <- function(db, n_sub, status, no_booster = FALSE) {
  conn <- dbConnect(SQLite(), db, flags = SQLITE_RO)
  on.exit(dbDisconnect(conn), add = TRUE)

  time <- GetProfile_DB(ProfileID$nTimeSub, individual = 1, compound = -1,
                        conn = conn, inhibition = FALSE)
  sub <- CompoundID$Substrate
  inh <- CompoundID$Inhibitor1

  prof <- vector("list", n_sub)
  pk <- vector("list", n_sub)
  step <- max(1, n_sub %/% 10)
  for (i in seq_len(n_sub)) {
    if (i %% step == 0 || i == n_sub) status("EXTRACTING ", i, "/", n_sub)
    if (no_booster) {
      # antiviral alone: its own profile is the exposure that drives the PD ("sub_inh" series)
      c_si <- GetProfile_DB(ProfileID$Csys, individual = i, compound = sub, conn = conn, inhibition = FALSE)
      prof[[i]] <- data.frame(id = i, series = "sub_inh", time = time, conc = c_si)
      a_sub <- GetAUCFrom_DB(ProfileID$Csys, sub, individual = i, conn = conn, allDoses = TRUE)
      a_sub$series <- "sub_inh"
      pk[[i]] <- a_sub
      next
    }
    c_si <- GetProfile_DB(ProfileID$Csys, individual = i, compound = sub, conn = conn, inhibition = TRUE)
    c_sn <- GetProfile_DB(ProfileID$Csys, individual = i, compound = sub, conn = conn, inhibition = FALSE)
    c_in <- GetProfile_DB(ProfileID$Csys, individual = i, compound = inh, conn = conn, inhibition = TRUE)
    prof[[i]] <- rbind(
      data.frame(id = i, series = "sub_inh",   time = time, conc = c_si),
      if (length(c_sn) == length(time)) data.frame(id = i, series = "sub_noinh", time = time, conc = c_sn),
      if (length(c_in) == length(time)) data.frame(id = i, series = "inh",       time = time, conc = c_in)
    )
    a_sub <- GetAUCFrom_DB(ProfileID$Csys, sub, individual = i, conn = conn, allDoses = TRUE)
    a_sub$series <- ifelse(a_sub$Inhibition == 1, "sub_inh", "sub_noinh")
    a_inh <- tryCatch(GetAUCFrom_DB(ProfileID$Csys, inh, individual = i, conn = conn, allDoses = TRUE),
                      error = function(e) NULL)
    if (!is.null(a_inh) && nrow(a_inh)) a_inh$series <- "inh"
    pk[[i]] <- rbind(a_sub, a_inh)
  }
  pk <- do.call(rbind, pk)
  pk$ProfileIndex <- as.character(pk$ProfileIndex) # integer64 -> character

  demo <- data.frame(id = seq_len(n_sub))
  for (v in c("Age", "Sex", "BW", "HT", "GFR", "SerumCreatinine")) {
    x <- tryCatch(GetAllIndividualValues_DB(IndividualValueID[[v]], conn), error = function(e) NULL)
    if (length(x) == n_sub) demo[[v]] <- x
  }

  list(profiles = do.call(rbind, prof), pk = pk, demo = demo)
}
