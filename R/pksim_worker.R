# ---------------------------------------------------------------------------
# PK-Sim worker (Open Systems Pharmacology). Sourced inside a separate
# background R process (callr::r_bg), exactly like R/sim_worker.R, so the
# engine never runs inside the Shiny process. It must be self-contained: no
# dependency on objects defined in the app.
#
# job = list(
#   type    = "info" | "simulate",
#   wksz    = absolute path to the .pkml simulation (historical field name),
#   run_dir = absolute path to the output folder for this job,
#   cfg     = APP_CONFIG,
#   engine  = "pksim",
#   model   = the drug entry's declaration for this .pkml (compounds, patches),
#   spec    = list(...)             # only for type == "simulate"
# )
#
# It writes the same files, in the same format, as the Simcyp worker:
# <run_dir>/status.log ending in " DONE" or " ERROR <msg>", <run_dir>/error.txt
# on failure, and <run_dir>/results.rds satisfying docs/pbpk_engine_contract.md.
#
# TWO THINGS THIS FILE EXISTS TO GET RIGHT
#
# 1. The .pkml files are NOT patched. Their READMEs say so in capitals. The
#    run-time patches are declared in the drug entry and applied here, and every
#    one is recorded in `applied` with its before and after value, so a patch
#    that silently failed to match is visible instead of invisible. Nothing is
#    patched that the drug entry did not ask for.
#
# 2. Units. PK-Sim reports minutes and molar concentration; this platform is
#    hours and mg/L throughout. The conversion uses ospsuite's own toUnit() with
#    the simulation's molecular weight rather than an MW written down by hand.
#
# VIRTUAL POPULATIONS
#
# A .pkml holds ONE individual. When the spec carries a `pop` block, this worker
# builds a PK-Sim virtual population instead (from the PK-Sim database that ships
# inside ospsuite -- no separate PK-Sim installation is needed) and simulates the
# model over it, so a PK-Sim run can be compared with a Simcyp population on
# equal terms rather than as a single median individual. Without that block the
# run is exactly what it was before, down to its run id.
#
# Three things that block makes load-bearing:
#   * the seed is part of the run id, so a stored population run reproduces. It
#     is passed to PK-Sim explicitly and the seed PK-Sim reports back is recorded.
#   * everything about the population in `applied` is READ BACK off the population
#     that was built, never echoed from the request -- the same rule the patches
#     already hold themselves to.
#   * a population parameter that a declared patch also sets would overwrite that
#     patch per individual, silently. That is refused, not warned about.
# ---------------------------------------------------------------------------

pksim_worker <- function(job) {
  dir.create(job$run_dir, recursive = TRUE, showWarnings = FALSE)
  status_file <- file.path(job$run_dir, "status.log")
  status <- function(...) {
    cat(format(Sys.time(), "%H:%M:%S"), paste0(...), "\n", file = status_file, append = TRUE)
  }

  tryCatch({
    suppressWarnings(suppressMessages(library(ospsuite)))
    status("ospsuite ", as.character(utils::packageVersion("ospsuite")),
           ", rSharp ", as.character(utils::packageVersion("rSharp")))

    decl <- job$model
    if (is.null(decl))
      stop("No PK-Sim model declaration was passed for ", basename(job$wksz),
           ". The drug entry must declare this .pkml under pbpk.pksim.models ",
           "with its compounds and its run-time patches.")

    status("Loading ", basename(job$wksz))
    # loadFromCache = FALSE is load-bearing, not caution: a "scale" patch
    # multiplies the value it finds, so a cached simulation carrying last run's
    # patched values would be scaled a second time.
    sim <- loadSimulation(job$wksz, loadFromCache = FALSE)

    # ---- dosing, read from the model rather than assumed --------------------
    dosing <- pksim_read_dosing(sim)
    status("Protocol: ", dosing$n_doses, " x ", signif(dosing$dose_mg, 4), " mg, tau ",
           signif(dosing$tau_h, 4), " h, to ", signif(dosing$end_h, 4), " h")

    if (identical(job$type, "info")) {
      saveRDS(list(text = pksim_info_text(job$wksz, decl, dosing), values = dosing),
              file.path(job$run_dir, "wsinfo.rds"))
      status("DONE")
      return(invisible(TRUE))
    }

    # ---- the declared patches ----------------------------------------------
    patches <- decl$patches
    status("Applying ", length(patches), " declared patch(es)")
    applied <- pksim_apply_patches(sim, patches)
    if (any(!applied$set_ok)) {
      bad <- paste(applied$setting[!applied$set_ok], collapse = "; ")
      stop("These declared patches did not apply: ", bad,
           ". The model's parameter paths may have changed; refusing to simulate ",
           "with a partly patched model.")
    }

    # ---- outputs ------------------------------------------------------------
    cmps <- pksim_compounds(decl)
    paths <- vapply(cmps, function(c) c$output, "")
    clearOutputs(sim)
    addOutputs(paths, sim)

    # ---- the virtual population, if one was asked for ----------------------
    # Built AFTER the patches so the clash check below sees the expanded patch
    # paths, and before the simulation so a bad population request costs nothing.
    pop_req <- pksim_pop_request(job$spec)
    pop_built <- NULL
    if (!is.null(pop_req)) {
      status("Building a ", pop_req$population, " population: ", pop_req$n, " subject(s), age ",
             pop_req$age_min, "-", pop_req$age_max, " y, ", pop_req$prop_female * 100,
             "% female, seed ", pop_req$seed)
      pop_built <- pksim_make_population(pop_req, sim, status)
      pksim_refuse_population_patch_clash(pop_built$pop, applied)
      status("Population built: ", pop_built$label)
    }

    status("SIMULATING ", length(paths), " output(s)",
           if (is.null(pop_built)) " for the individual in the model file"
           else paste0(" over ", pop_built$n, " subject(s)"))
    t0 <- Sys.time()
    res <- if (is.null(pop_built)) runSimulations(sim)[[1]]
           else runSimulations(simulations = sim, population = pop_built$pop)[[1]]
    sim_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (is.null(res)) stop("runSimulations() returned nothing.")
    status("Simulation finished in ", round(sim_secs), " s")

    status("Converting to hours and ", job$cfg$conc_unit)
    prof <- pksim_profiles(res, sim, cmps)
    pk <- pksim_pk_table(prof, dosing)
    if (!is.null(pop_built) && prof$n_sub != pop_built$n)
      stop("The population held ", pop_built$n, " subject(s) but the results carry ",
           prof$n_sub, ". Refusing to store a profile whose subjects do not match ",
           "the population its demographics come from.")

    applied <- rbind(
      data.frame(setting = "pksim_model", set_ok = TRUE, engine_value = basename(job$wksz),
                 patch_from = NA_character_, patch_to = NA_character_),
      data.frame(setting = "dose_mg", set_ok = TRUE, engine_value = as.character(signif(dosing$dose_mg, 6)),
                 patch_from = NA_character_, patch_to = NA_character_),
      data.frame(setting = "tau_h", set_ok = TRUE, engine_value = as.character(signif(dosing$tau_h, 6)),
                 patch_from = NA_character_, patch_to = NA_character_),
      data.frame(setting = "n_doses", set_ok = TRUE, engine_value = as.character(dosing$n_doses),
                 patch_from = NA_character_, patch_to = NA_character_),
      data.frame(setting = "duration_h", set_ok = TRUE, engine_value = as.character(signif(dosing$end_h, 6)),
                 patch_from = NA_character_, patch_to = NA_character_),
      if (is.null(pop_built)) NULL else pop_built$applied,
      applied
    )
    write.csv(applied, file.path(job$run_dir, "applied_settings.csv"), row.names = FALSE)

    out <- list(
      profiles = prof$profiles,
      pk = pk,
      # Without a population a single-individual .pkml has no demographics to
      # report. Stated rather than faked: the app shows a demographics column only
      # when it is present and complete.
      demo = if (is.null(pop_built)) data.frame(id = 1L) else pop_built$demo,
      spec = job$spec,
      applied = applied,
      meta = list(
        sim_secs = sim_secs, n_sub = prof$n_sub, finished = Sys.time(),
        ospsuite = as.character(utils::packageVersion("ospsuite")),
        rsharp = as.character(utils::packageVersion("rSharp")),
        pksim_model = job$wksz,
        # What the profiles actually represent. A built population describes
        # itself; otherwise this is the drug entry's own statement about the
        # individual stored in the .pkml.
        population = if (!is.null(pop_built)) pop_built$label
                     else if (is.null(decl$population)) NA_character_ else as.character(decl$population),
        pop_seed = if (is.null(pop_built)) NA_integer_ else pop_built$seed,
        n_patches = nrow(applied[!is.na(applied$patch_from), ]),
        conc_unit = job$cfg$conc_unit
      )
    )
    saveRDS(out, file.path(job$run_dir, "results.rds"))
    status("DONE")
    invisible(TRUE)
  }, error = function(e) {
    status("ERROR ", conditionMessage(e))
    writeLines(conditionMessage(e), file.path(job$run_dir, "error.txt"))
    invisible(FALSE)
  })
}

# ---- patches ----------------------------------------------------------------

# Apply the drug entry's declared run-time patches and report every one.
#
# Three operations, which is all the README patches need:
#   set          value becomes `value`
#   scale        value becomes old * `factor`
#   scale_by_ref value becomes old * `factor` / (value of `ref_path`)
#
# Returns the `applied` rows: setting, set_ok, engine_value (read back AFTER
# setting, never the value we asked for) plus the before and after values, so a
# patch that is a no-op on this model is visibly a no-op rather than unmentioned.
pksim_apply_patches <- function(sim, patches) {
  if (is.null(patches) || !length(patches)) return(pksim_applied_empty())
  rows <- lapply(seq_along(patches), function(i) {
    p <- patches[[i]]
    path <- as.character(p$path)
    op <- as.character(p$op)
    hits <- ospsuite::getAllParametersMatching(path, sim)
    if (!length(hits))
      return(data.frame(setting = paste0("patch: ", path), set_ok = FALSE,
                        engine_value = "no parameter matched this path",
                        patch_from = NA_character_, patch_to = NA_character_))
    do.call(rbind, lapply(seq_along(hits), function(j) {
      x <- hits[[j]]
      old <- x$value
      target <- switch(op,
        set = as.numeric(p$value),
        scale = old * as.numeric(p$factor),
        scale_by_ref = {
          ref <- ospsuite::getAllParametersMatching(as.character(p$ref_path), sim)
          if (!length(ref))
            return(data.frame(setting = paste0("patch: ", x$path), set_ok = FALSE,
                              engine_value = paste0("ref_path matched nothing: ", p$ref_path),
                              patch_from = NA_character_, patch_to = NA_character_))
          old * as.numeric(p$factor) / ref[[1]]$value
        },
        stop("Unknown patch op '", op, "' for ", path,
             ". Known ops: set, scale, scale_by_ref."))
      if (is.data.frame(target)) return(target)       # the ref_path failure above
      ospsuite::setParameterValues(x, target)
      got <- x$value
      data.frame(
        setting = paste0("patch: ", x$path),
        # read back and compare, the same contract the Simcyp worker holds itself to
        set_ok = isTRUE(all.equal(got, target, tolerance = 1e-9)),
        engine_value = format(got, digits = 8),
        patch_from = format(old, digits = 8),
        patch_to = format(got, digits = 8)
      )
    }))
  })
  do.call(rbind, rows)
}

pksim_applied_empty <- function()
  data.frame(setting = character(), set_ok = logical(), engine_value = character(),
             patch_from = character(), patch_to = character())

# ---- virtual populations ----------------------------------------------------

# The population the spec asks for, or NULL. Validated here rather than trusted:
# this worker is handed a spec that was written by the app, but it is also handed
# one read back off disk by the regression scripts, and a half-specified
# population would otherwise reach PK-Sim as silent defaults.
pksim_pop_request <- function(spec) {
  # [["pop"]], never $pop: `$` partial-matches on a list, and a spec that carried
  # `population_file` would answer to `$pop` with a file name.
  p <- spec[["pop"]]
  if (is.null(p) || !length(p)) return(NULL)
  num <- function(x, what) {
    v <- suppressWarnings(as.numeric(x)[1])
    if (!length(v) || !is.finite(v))
      stop("The population request in this run's settings has no usable ", what, ".")
    v
  }
  nm <- as.character(p[["population"]] %||% "")[1]
  if (!nzchar(nm)) stop("The population request in this run's settings names no population.")
  n <- as.integer(num(p[["n"]], "subject count"))
  if (n < 1L) stop("A virtual population needs at least one subject; this one asks for ", n, ".")
  amin <- num(p[["age_min"]], "minimum age"); amax <- num(p[["age_max"]], "maximum age")
  if (amin > amax) stop("The population's minimum age (", amin, " y) is above its maximum (", amax, " y).")
  pf <- num(p[["prop_female"]], "proportion female")
  if (pf < 0 || pf > 1)
    stop("The population's proportion female is ", pf,
         "; this platform states it as a fraction between 0 and 1.")
  list(population = nm, n = n, age_min = amin, age_max = amax,
       prop_female = pf, seed = as.integer(num(p[["seed"]], "seed")))
}

# Build the population, and describe what was actually built.
#
# proportionOfFemales is a PERCENTAGE in PK-Sim and a fraction (0-1) everywhere in
# this platform, including the control on the page and every stored Simcyp spec.
# The x100 below is the whole of that conversion and the only place it happens.
pksim_make_population <- function(req, sim, status) {
  known <- tryCatch(unlist(ospsuite::HumanPopulation, use.names = FALSE),
                    error = function(e) character())
  if (length(known) && !req$population %in% known)
    stop("PK-Sim has no population called '", req$population, "'. The populations this ",
         "ospsuite build offers are: ", paste(sort(known), collapse = ", "),
         ". The engine registry's `populations` list has drifted from the package.")

  ospsuite::initPKSim()
  pc <- ospsuite::createPopulationCharacteristics(
    species = ospsuite::Species$Human,
    population = req$population,
    numberOfIndividuals = req$n,
    proportionOfFemales = req$prop_female * 100,
    ageMin = req$age_min, ageMax = req$age_max,
    seed = req$seed)
  built <- ospsuite::createPopulation(populationCharacteristics = pc)
  pop <- built$population
  if (is.null(pop)) stop("createPopulation() returned no population.")
  n <- as.integer(pop$count)
  if (n != req$n)
    stop("Asked PK-Sim for ", req$n, " subject(s) and got ", n,
         ". Refusing to store a population that is not the one requested.")

  demo <- pksim_population_demo(built, sim)
  seed <- suppressWarnings(as.integer(built$seed %||% req$seed))
  # Everything here is read off the population that exists, not off the request:
  # the age range and sex split are what PK-Sim drew, which is what the profiles
  # represent. Where the two differ, both are shown.
  age <- if ("Age" %in% names(demo)) demo$Age else NA_real_
  n_f <- if ("Sex" %in% names(demo)) sum(demo$Sex == "F") else NA_integer_
  row <- function(setting, value) data.frame(setting = setting, set_ok = TRUE,
    engine_value = as.character(value), patch_from = NA_character_, patch_to = NA_character_)
  applied <- rbind(
    row("population", req$population),
    row("population_subjects", n),
    row("population_seed", seed),
    row("population_age_y", if (all(is.na(age))) "not reported by the population"
        else sprintf("%g to %g drawn (%g to %g requested)",
                     signif(min(age), 4), signif(max(age), 4), req$age_min, req$age_max)),
    row("population_female", if (is.na(n_f)) "not reported by the population"
        else sprintf("%d of %d drawn (%g%% requested)", n_f, n, req$prop_female * 100))
  )
  list(pop = pop, n = n, demo = demo, seed = seed, applied = applied,
       label = sprintf("%s, PK-Sim virtual population, n = %d, age %g-%g y, %g%% female, seed %d",
                       req$population, n, req$age_min, req$age_max, req$prop_female * 100, seed))
}

# Demographics in the contract's shape: id plus any of Age, Sex, BW, HT, GFR.
#
# Units go through ospsuite's own toUnit() against the simulation's own parameter,
# never a factor written down here: populationToDataFrame() returns PK-Sim BASE
# units, in which height is decimetres, so a hand conversion is exactly how a
# population ends up ten times too short.
#
# GFR needs a word. PK-Sim's population carries no GFR column -- it carries a
# specific rate per kilogram of kidney, and the app (and its covariate plot) want
# mL/min, which is what Simcyp reports. The conversion is PK-Sim's own identity,
# GFR = GFR (specific) x kidney volume, and it is CHECKED against the
# simulation's own GFR parameter first: if the identity does not hold on this
# model, GFR is left out of the table rather than derived anyway. A missing
# column is honest; a wrong one is not.
pksim_population_demo <- function(built, sim) {
  pop <- built$population
  df <- ospsuite::populationToDataFrame(pop)
  ids <- as.integer(df$IndividualId)
  if (length(ids) && min(ids) == 0L) ids <- ids + 1L     # PK-Sim ids from 0, the app from 1
  o <- order(ids)
  df <- df[o, , drop = FALSE]
  out <- data.frame(id = ids[o])

  param <- function(path) tryCatch(ospsuite::getAllParametersMatching(path, sim)[[1]],
                                   error = function(e) NULL)
  in_unit <- function(path, values, unit) {
    p <- param(path)
    if (is.null(p) || is.null(values) || !length(values) || any(!is.finite(values))) return(NULL)
    tryCatch(as.numeric(ospsuite::toUnit(p, values, unit)), error = function(e) NULL)
  }
  add <- function(name, values) if (!is.null(values) && length(values) == nrow(out) &&
                                    all(is.finite(values))) out[[name]] <<- values

  add("Age", in_unit("Organism|Age", df[["Organism|Age"]], "year(s)"))
  # MALE/FEMALE is PK-Sim's own wording; M/F is what every stored Simcyp run uses
  # and what the Population table and covariate plot read. Anything else leaves
  # the column out rather than guessing.
  sx <- as.character(df$Gender)
  sx <- ifelse(sx == "MALE", "M", ifelse(sx == "FEMALE", "F", NA_character_))
  if (length(sx) == nrow(out) && !anyNA(sx)) out$Sex <- sx
  add("BW", in_unit("Organism|Weight", df[["Organism|Weight"]], "kg"))
  add("HT", in_unit("Organism|Height", df[["Organism|Height"]], "cm"))

  p_gfr <- param("Organism|Kidney|GFR")
  p_spec <- param("Organism|Kidney|GFR (specific)")
  p_vol <- param("Organism|Kidney|Volume")
  identity_holds <- !is.null(p_gfr) && !is.null(p_spec) && !is.null(p_vol) &&
    isTRUE(all.equal(p_spec$value * p_vol$value, p_gfr$value, tolerance = 1e-6))
  if (identity_holds) {
    gs <- built$derivedParameters[["Organism|Kidney|GFR (specific)"]]
    vol <- tryCatch(pop$getParameterValues("Organism|Kidney|Volume"), error = function(e) NULL)
    if (!is.null(gs) && !is.null(vol) && length(gs) == length(vol))
      add("GFR", in_unit("Organism|Kidney|GFR", (gs * vol)[o], "ml/min"))
  }
  out
}

# A population sets its parameters per individual, after the model is patched. So
# a population parameter that a declared patch also sets overwrites that patch,
# individual by individual, with nothing in `applied` to show it: the patch would
# still read back as applied. That is refused rather than reported, for the same
# reason a patch whose path matches nothing is refused -- the alternative is a
# partly patched model that looks fully patched.
pksim_refuse_population_patch_clash <- function(pop, applied) {
  pp <- tryCatch(as.character(pop$allParameterPaths), error = function(e) character())
  if (!length(pp) || is.null(applied) || !nrow(applied)) return(invisible(TRUE))
  is_patch <- grepl("^patch: ", applied$setting)
  patched <- sub("^patch: ", "", applied$setting[is_patch])
  clash <- intersect(patched, pp)
  if (length(clash))
    stop("The virtual population sets ", length(clash), " parameter(s) that this model's ",
         "declared run-time patches also set: ", paste(clash, collapse = "; "),
         ". The population is applied per individual after the patches, so each patch would be ",
         "silently overwritten while still reading back as applied. Refusing to simulate.")
  invisible(TRUE)
}

# ---- the model's own protocol -----------------------------------------------

# Dose, interval and number of doses read out of the simulation, so `applied`
# reports what the model actually does rather than what the drug entry claims.
pksim_read_dosing <- function(sim) {
  dose <- ospsuite::getAllParametersMatching("**|ProtocolSchemaItem|Dose", sim)
  st <- ospsuite::getAllParametersMatching("**|ProtocolSchemaItem|Start time", sim)
  starts <- sort(vapply(seq_along(st), function(i) st[[i]]$value, 0)) / 60     # min -> h
  doses_mg <- vapply(seq_along(dose), function(i) dose[[i]]$value, 0) * 1e6    # kg  -> mg
  end_h <- sim$outputSchema$endTime / 60
  list(
    dose_mg = if (length(doses_mg)) doses_mg[1] else NA_real_,
    n_doses = length(starts),
    start_h = starts,
    tau_h = if (length(starts) > 1) stats::median(diff(starts)) else NA_real_,
    end_h = end_h,
    doses_uniform = length(unique(signif(doses_mg, 10))) <= 1
  )
}

pksim_info_text <- function(pkml, decl, dosing) c(
  paste("PK-Sim simulation:", basename(pkml)),
  paste("Label:", if (is.null(decl$label)) "(none declared)" else decl$label),
  paste("Protocol:", dosing$n_doses, "x", signif(dosing$dose_mg, 4), "mg every",
        signif(dosing$tau_h, 4), "h, simulated to", signif(dosing$end_h, 4), "h"),
  paste("Population:", if (is.null(decl$population)) "(none declared)" else decl$population),
  paste("Declared run-time patches:", length(decl$patches))
)

# The compounds this model contributes, each mapped to a contract series name.
pksim_compounds <- function(decl) {
  cs <- decl$compounds
  if (is.null(cs) || !length(cs))
    stop("The PK-Sim model declaration lists no compounds, so there is nothing to read.")
  lapply(cs, function(c) {
    name <- as.character(c$name)
    series <- as.character(c$series)
    if (!series %in% c("sub_inh", "sub_noinh", "inh"))
      stop("Compound '", name, "' is mapped to series '", series,
           "', which is not one of sub_inh, sub_noinh, inh.")
    list(name = name, series = series,
         output = if (is.null(c$output))
           sprintf("Organism|PeripheralVenousBlood|%s|Plasma (Peripheral Venous Blood)", name)
         else as.character(c$output))
  })
}

# ---- results ----------------------------------------------------------------

# profiles in the contract's shape: id, series, time (h), conc (mg/L).
pksim_profiles <- function(res, sim, cmps) {
  parts <- lapply(cmps, function(c) {
    v <- ospsuite::getOutputValues(res, quantitiesOrPaths = c$output)
    d <- v[["data"]]
    if (is.null(d) || !nrow(d))
      stop("The simulation produced no values for ", c$output,
           ". Check that this compound is in this .pkml.")
    if (!c$output %in% names(d))
      stop("Output path not found in the results: ", c$output)
    q <- ospsuite::getQuantity(c$output, sim)
    # ospsuite's own conversion, with the simulation's molecular weight: a molar
    # concentration cannot become mg/L without it, and hard-coding an MW here is
    # exactly how a profile ends up wrong by a factor of the molecular weight.
    conc <- ospsuite::toUnit(q, d[[c$output]], "mg/l", molWeight = sim$molWeightFor(c$output))
    data.frame(id = as.integer(d$IndividualId %||% 1L) + 0L,
               series = c$series,
               time = d$Time / 60,                 # minutes -> hours
               conc = as.numeric(conc))
  })
  p <- do.call(rbind, parts)
  p$id <- as.integer(p$id)
  if (min(p$id) == 0L) p$id <- p$id + 1L            # PK-Sim ids from 0, the app from 1
  list(profiles = p[order(p$series, p$id, p$time), ], n_sub = length(unique(p$id)))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Per-dose PK in the Simcyp worker's column layout, computed from the profile.
#
# The four columns Simcyp derives from a terminal-phase fit (AUCinf, HalfLife,
# LambdaZ, AccumulationIndex) are left NA rather than estimated here: nothing in
# the app reads them, and a half-life invented by this worker would look exactly
# like one the engine reported.
pksim_pk_table <- function(prof, dosing) {
  p <- prof$profiles
  starts <- dosing$start_h
  rows <- list()
  for (s in unique(p$series)) {
    for (i in unique(p$id)) {
      d <- p[p$series == s & p$id == i, ]
      d <- d[order(d$time), ]
      if (!nrow(d)) next
      win <- function(a, b, k) {
        g <- d[d$time >= a - 1e-9 & d$time <= b + 1e-9, ]
        if (nrow(g) < 2) return(NULL)
        auc <- sum(diff(g$time) * (utils::head(g$conc, -1) + utils::tail(g$conc, -1)) / 2)
        data.frame(
          ProfileIndex = paste0("pksim-", s), Individual = as.integer(i),
          Inhibition = if (identical(s, "sub_noinh")) 0L else 1L, DiffStoreIndex = 0L,
          Dose = as.integer(k), StartTime = a, EndTime = b,
          Tmin = g$time[which.min(g$conc)], Tmax = g$time[which.max(g$conc)],
          Cmin = min(g$conc), Cmax = max(g$conc), AUC = auc,
          AUCinf = NA_real_, HalfLife = NA_real_, AccumulationIndex = NA_real_,
          Cfirst = g$conc[1], Clast = g$conc[nrow(g)], LambdaZ = NA_real_,
          series = s, stringsAsFactors = FALSE
        )
      }
      rows[[length(rows) + 1L]] <- win(min(d$time), max(d$time), -1L)   # whole profile
      for (k in seq_along(starts)) {
        a <- starts[k]
        b <- if (k < length(starts)) starts[k + 1L] else max(d$time)
        rows[[length(rows) + 1L]] <- win(a, b, k)
      }
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) stop("No dosing interval fell inside the simulated time range.")
  out
}
