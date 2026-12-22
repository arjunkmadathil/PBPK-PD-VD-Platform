# ---------------------------------------------------------------------------
# Launching Simcyp jobs in background R processes, caching, and run history.
# ---------------------------------------------------------------------------

app_dir <- function() normalizePath(getwd(), winslash = "/")

list_workspaces <- function(cfg = APP_CONFIG, drug = NULL) {
  if (!is.null(drug)) return(drug_workspaces(drug_get(drug), app_dir()))   # the drug's own workspaces
  dirs <- file.path(app_dir(), cfg$workspace_dirs)
  f <- unlist(lapply(dirs[dir.exists(dirs)], list.files, pattern = "\\.wksz$", full.names = TRUE))
  f <- normalizePath(unique(f), winslash = "/")
  stats::setNames(f, basename(f))
}

# Model files offered for an engine, optionally restricted to one drug's own.
# Simcyp is delegated to list_workspaces() unchanged, so the reference path is
# byte-for-byte the function it has always called.
list_engine_models <- function(engine = PBPK_DEFAULT_ENGINE, drug = NULL, cfg = APP_CONFIG) {
  if (identical(engine, PBPK_DEFAULT_ENGINE)) return(list_workspaces(cfg, drug))
  all <- pbpk_engine_models(engine, app_dir())
  if (is.null(drug) || !length(all)) return(all)
  want <- basename(drug_pbpk_model_names(drug_get(drug), engine))
  all[basename(names(all)) %in% want]
}

list_populations <- function(cfg = APP_CONFIG) {
  if (!dir.exists(cfg$simcyp_pop_dir)) return(character())
  sort(list.files(cfg$simcyp_pop_dir, pattern = "\\.lbrz$"))
}

file_md5 <- function(path) unname(tools::md5sum(path))

# The run id is a hash of the model file's contents and every setting, so an
# identical request reuses the stored result instead of re-simulating.
run_id_for <- function(spec) {
  key <- spec
  key$workspace <- file_md5(spec_model_file(spec))
  key$label <- NULL # a label does not change the simulation
  if (identical(spec_drug(spec), DEFAULT_DRUG)) key$drug <- NULL   # keeps ids of runs made before the Drug Library
  # The engine is dropped at the reference engine, so naming "simcyp" explicitly
  # hashes exactly as a run made before engines were selectable. Two engines given
  # the same settings are different results and must not share an id.
  if (identical(spec_engine(spec), PBPK_DEFAULT_ENGINE)) key$engine <- NULL
  else key$engine <- spec_engine(spec)
  # A spec reaches this function two ways: live off the page, and read back out of
  # spec.json. jsonlite writes a double 20 as `20` and reads it back as an INTEGER,
  # so the two hash differently -- and a stored population run would then never be
  # recognised as cached, re-simulating every time. The population block is
  # therefore canonicalised: numbers to double, fields in a fixed order.
  #
  # Deliberately only this block. Normalising the rest would move the id of every
  # run stored before populations existed, which is the one thing that must not
  # happen; those fields have always been hashed exactly as the page produced them.
  # `[["pop"]]`, never `$pop`: `$` on a list partial-matches, and a Simcyp spec's
  # `population_file` would answer to `$pop`. That silently rewrote every stored
  # Simcyp run's key the first time this was written with `$`.
  if (!is.null(key[["pop"]]) && length(key[["pop"]])) {
    p <- lapply(key[["pop"]], function(x) if (is.numeric(x)) as.double(x) else as.character(x))
    key[["pop"]] <- p[order(names(p))]
  }
  substr(digest::digest(key, algo = "sha1"), 1, 12)
}

runs_root <- function(cfg = APP_CONFIG) {
  d <- file.path(app_dir(), cfg$runs_dir)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

start_job <- function(type, wksz, run_dir, spec = NULL, cfg = APP_CONFIG, drug = NULL, engine_from_drug = TRUE) {
  # each drug runs on its own Simcyp engine version (Drug Library)
  d <- if (!is.null(spec)) spec_drug(spec) else if (!is.null(drug)) drug else DEFAULT_DRUG
  if (engine_from_drug) cfg <- drug_engine_cfg(drug_get(d), cfg)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  unlink(file.path(run_dir, c("status.log", "error.txt")))
  if (!is.null(spec)) {
    jsonlite::write_json(spec, file.path(run_dir, "spec.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  # Which engine runs this job, and so which worker. The worker is found by name
  # from the engine registry; `wksz` is its model file whatever the engine (the
  # field keeps its historical name so no stored spec has to be rewritten).
  eng <- pbpk_engine(if (!is.null(spec)) spec_engine(spec) else PBPK_DEFAULT_ENGINE)
  av <- pbpk_engine_available(eng$id, app_dir())
  if (!identical(eng$id, PBPK_DEFAULT_ENGINE) && !isTRUE(av$ok))
    stop(eng$label, " cannot run here: ", av$why)

  job <- list(type = type, wksz = normalizePath(wksz), run_dir = normalizePath(run_dir),
              cfg = cfg, spec = spec, engine = eng$id)
  # A non-Simcyp model carries a declaration in the drug entry: which compound is
  # which contract series, and the run-time patches that must be applied because
  # they are deliberately not stored in the model file. The worker is handed that
  # declaration rather than loading the drug library itself, so it stays
  # self-contained; a model with no declaration is refused in the worker.
  if (!identical(eng$id, PBPK_DEFAULT_ENGINE))
    job$model <- drug_pbpk_model(drug_get(d), wksz, eng$id)
  worker_file <- normalizePath(file.path(app_dir(), eng$worker_file))
  worker_fn <- eng$worker_fn
  proc <- callr::r_bg(
    function(worker_file, worker_fn, job) {
      source(worker_file)
      get(worker_fn, mode = "function")(job)
    },
    args = list(worker_file = worker_file, worker_fn = worker_fn, job = job),
    stdout = file.path(run_dir, "engine_stdout.log"),
    stderr = file.path(run_dir, "engine_stderr.log"),
    supervise = TRUE
  )
  list(proc = proc, run_dir = run_dir, type = type, started = Sys.time(), spec = spec)
}

# ---- paper populations and regimen sets for the PBPK layer -----------------------------
# Virtual populations used in the paper (Methods, Table S4); 50% female throughout.
#
# A PRESET IS A PATIENT GROUP, NOT A POPULATION FILE. The group is the scientific
# object -- the paper's healthy adults, its older adults, and so on -- and each
# engine states how IT realises that group under `engines`. That indirection is
# what lets the PBPK-PD-VD chain run on either engine: the outcome layer matches a
# profile to a patient group, and no longer to a Simcyp population's file name.
#
#   population  the Simcyp .lbrz. Kept as a top-level field, unchanged, because
#               apply_preset() and every stored spec already use it.
#   engines     per engine: how that engine realises this group, and how good the
#               realisation is.
#     status    "validated"  the population the paper actually used for this group
#               "stand_in"   a different population standing in for it. It is NOT
#                            the same cohort and the app says so wherever it is used
#               (absent)     this engine cannot realise this group; it is not offered
#
# PK-Sim's own list has no comorbidity and no renal-impairment population, so it
# realises two of the four groups and the other two are simply not offered for it.
#
# Asian_Tanaka_1996 was marked "stand_in" when this registry was written, and the
# team accepted it as "validated" for the HV and Geri groups on 2026-12-06. That is
# their scientific call, recorded here because it is the only thing in this file
# that is a judgement rather than a fact about the software. What was measured is
# unchanged and is NOT hidden by the word: it is East Asian adults as Sim-Chinese
# Healthy Volunteers is, but from a different source, and the cross-engine
# comparison puts the consequence at a ritonavir Cmax ratio of about 0.50. The
# `note` on each realisation still states the cohort difference, the page still
# shows it, and "Individuals simulated" is still a stated confounder on the
# comparison view. Only the label changed.
PBPK_PRESETS <- list(
  HV   = list(label = "Healthy adults (Chinese HV, 20–64 y)", population = "Sim-Chinese Healthy Volunteers.lbrz",
              age = c(20, 64), sub_dose = 300, groups = "HV",
              engines = list(
                simcyp = list(population = "Sim-Chinese Healthy Volunteers.lbrz", status = "validated"),
                pksim  = list(population = "Asian_Tanaka_1996", status = "validated",
                              note = paste("East Asian adults from Tanaka 1996, accepted for this group in place of",
                                           "the paper's Sim-Chinese Healthy Volunteers. A different source cohort:",
                                           "the two engines' ritonavir Cmax differ by about a factor of two, so an",
                                           "overlay of the two is still a comparison across populations.")))),
  Geri = list(label = "Older adults (Chinese geriatric, 65–95 y)", population = "Sim-Chinese Geriatric.lbrz",
              age = c(65, 95), sub_dose = 300, groups = "Geri",
              engines = list(
                simcyp = list(population = "Sim-Chinese Geriatric.lbrz", status = "validated"),
                pksim  = list(population = "Asian_Tanaka_1996", status = "validated",
                              note = paste("The same East Asian population drawn over 65-95 y. PK-Sim has no",
                                           "dedicated geriatric population, so ageing this one is what realises",
                                           "the group; age is the only thing that differs from the HV draw.")))),
  GEN  = list(label = "General adults – DM, CCI ≥5 (Chinese, 20–64 y)", population = "Sim-Chinese.lbrz",
              age = c(20, 64), sub_dose = 300, groups = c("DM", "CCI"),
              engines = list(
                simcyp = list(population = "Sim-Chinese.lbrz", status = "validated"))),
  CKD  = list(label = "Moderate CKD (renal impaired, 150 mg, 20–65 y)", population = "Sim-Renal Impaired_Moderate.lbrz",
              age = c(20, 65), sub_dose = 150, groups = "CKD",
              engines = list(
                simcyp = list(population = "Sim-Renal Impaired_Moderate.lbrz", status = "validated")))
)

# How an engine realises a patient group, or NULL if it cannot.
pbpk_group_for_engine <- function(key, engine = PBPK_DEFAULT_ENGINE) {
  p <- PBPK_PRESETS[[key]]
  if (is.null(p)) return(NULL)
  e <- p$engines[[engine]]
  if (is.null(e) || !nzchar(as.character(e$population %||% ""))) return(NULL)
  c(list(key = key, label = p$label, age = p$age, sub_dose = p$sub_dose, groups = p$groups), e)
}

# The patient groups an engine can actually run, newest concern first: a group an
# engine cannot realise is not offered at all, rather than offered and then failing.
pbpk_groups_for_engine <- function(engine = PBPK_DEFAULT_ENGINE) {
  keys <- names(PBPK_PRESETS)
  keys[!vapply(keys, function(k) is.null(pbpk_group_for_engine(k, engine)), TRUE)]
}

# Choices for the population control, labelled with the realisation so a stand-in
# is never picked without seeing that it is one.
pbpk_group_choices <- function(engine = PBPK_DEFAULT_ENGINE) {
  keys <- pbpk_groups_for_engine(engine)
  if (!length(keys)) return(character())
  stats::setNames(keys, vapply(keys, function(k) {
    g <- pbpk_group_for_engine(k, engine)
    pop <- sub("\\.lbrz$", "", g$population)
    if (identical(g$status, "validated")) sprintf("%s — %s", g$label, pop)
    else sprintf("%s — %s (stand-in)", g$label, pop)
  }, ""))
}

# Which patient group a stored run represents, whatever engine produced it. This is
# what the outcome layer matches on now. A run whose population is not a declared
# realisation of any group belongs to none, and stays out of the Tier 1 lists
# exactly as an unmatched Simcyp population always has.
pbpk_group_of_spec <- function(spec) {
  eng <- spec_engine(spec)
  pop <- if (identical(eng, PBPK_DEFAULT_ENGINE)) as.character(spec$population_file %||% "")
         else as.character(spec[["pop"]][["population"]] %||% "")
  if (!nzchar(pop)) return(NA_character_)
  for (k in names(PBPK_PRESETS)) {
    g <- pbpk_group_for_engine(k, eng)
    if (!is.null(g) && identical(as.character(g$population), pop)) {
      # one PK-Sim population realises two groups, told apart by the age range
      if (!identical(eng, PBPK_DEFAULT_ENGINE)) {
        a <- suppressWarnings(as.numeric(spec[["pop"]][["age_min"]] %||% NA))
        if (is.finite(a) && abs(a - g$age[1]) > 1e-9) next
      }
      return(k)
    }
  }
  NA_character_
}

# Regimens from the paper's experiments; dose escalation scales nirmatrelvir only (600/100, 900/100 mg).
REGIMEN_SET <- c(d7 = "7 days", d8 = "8 days", d9 = "9 days", d10 = "10 days",
                 x2 = "2× nirmatrelvir, 5 days", x3 = "3× nirmatrelvir, 5 days")

apply_preset <- function(spec, key) {
  p <- PBPK_PRESETS[[key]]
  spec$population_file <- p$population
  spec$age_min <- p$age[1]; spec$age_max <- p$age[2]
  spec$prop_female <- 0.5
  spec$sub_dose <- p$sub_dose
  spec
}

regimen_duration <- function(s) max((s$sub_ndoses - 1) * s$sub_tau, (s$inh_ndoses - 1) * s$inh_tau) + 48

derive_regimen <- function(spec, code) {
  s <- spec
  if (startsWith(code, "d")) {
    days <- as.numeric(sub("^d", "", code))
    s$sub_ndoses <- as.integer(round(days * 24 / s$sub_tau))
    s$inh_ndoses <- as.integer(round(days * 24 / s$inh_tau))
  } else {
    s$sub_dose <- spec$sub_dose * as.numeric(sub("^x", "", code))
  }
  s$duration <- regimen_duration(s)
  s$label <- paste(c(if (nzchar(spec$label %||% "")) spec$label, REGIMEN_SET[[code]]), collapse = " · ")
  s
}

# ---- PBPK-PD-VD jobs (rxode2; no Simcyp licence needed) ---------------------------
vd_runs_root <- function(cfg = APP_CONFIG) {
  d <- file.path(app_dir(), cfg$vd_runs_dir)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

vd_run_id_for <- function(spec) {
  key <- spec
  key$label <- NULL
  # PBPK run ids are already content hashes. A window-only run has none: it names its
  # drug instead, and `drug` is absent from every run made before that was possible,
  # so the two kinds of run can never collide on a hash.
  key$pbpk_run_dir <- if (vd_spec_window_only(spec)) NULL else basename(spec$pbpk_run_dir)
  # the VD model's own version is hashed; naming the reference model explicitly
  # hashes like a run made before models were selectable
  mid <- spec_vd_model(spec)
  key$model <- NULL
  key$model_version <- (if (identical(mid, VD_DEFAULT_MODEL)) VD_SPEC else vd_load_model(mid))$version
  if (!identical(mid, VD_DEFAULT_MODEL)) key$model <- mid
  # dropped here and re-added below only when the set is not the drug's default, so
  # that naming the default explicitly hashes like a run made before pd_sets existed
  key$pd_set <- NULL
  # the default incubation (4 d, varying between patients) hashes like runs made before it was selectable
  if (isTRUE(all.equal(key$incub_median, VD_SPEC$incubation$median)) && isTRUE(key$incub_vary)) {
    key$incub_median <- NULL; key$incub_vary <- NULL
  }
  # for drugs other than the reference, the drug's PD values are part of the result
  dr <- tryCatch(spec_vd_drug(spec), error = function(e) NULL)
  if (!is.null(dr)) {
    d   <- drug_get(dr)
    set <- spec_pd_set(spec, d)
    if (!identical(dr, DEFAULT_DRUG)) key$drug_pd <- drug_pd(d, set)
    # A PD set other than the drug's own default changes the result for EVERY drug,
    # the reference included. Without this two sets would share a run id, and the
    # cache would hand back the first set's results for the second.
    if (!identical(set, drug_pd_default_id(d))) {
      key$pd_set  <- set
      key$drug_pd <- drug_pd(d, set)
    }
  }
  substr(digest::digest(key, algo = "sha1"), 1, 12)
}

start_vd_job <- function(spec, run_dir, cfg = APP_CONFIG) {
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  unlink(file.path(run_dir, c("status.log", "error.txt")))
  jsonlite::write_json(spec, file.path(run_dir, "spec.json"), auto_unbox = TRUE, pretty = TRUE)
  # PD values and molecular weight of the drug: the PBPK profile's, or the one the
  # spec names when it has no profile
  dr  <- spec_vd_drug(spec)
  d   <- drug_get(dr)
  set <- spec_pd_set(spec, d)
  # pd = NULL means "use the fitted PD built into VD_SPEC". That is only right for the
  # reference drug on its own default set; any other set must be passed through.
  use_builtin <- identical(dr, DEFAULT_DRUG) && identical(set, drug_pd_default_id(d))
  job <- list(type = "vd", run_dir = normalizePath(run_dir), spec = spec,
              draws_dir = normalizePath(file.path(app_dir(), cfg$draws_dir)),
              cache_dir = file.path(app_dir(), ".rxcache"), conc_unit = cfg$conc_unit,
              drug = dr, pd = if (use_builtin) NULL else drug_pd(d, set),
              pd_set = drug_pd_set(d, set),   # the engine reads its anchor (exposure vs effect)
              model_id = spec_vd_model(spec), # which registry entry to simulate
              mw = drug_pd(d, set)$MW)
  files <- normalizePath(file.path(app_dir(), "R", c("vd_spec.R", "vd_engine.R")))
  proc <- callr::r_bg(
    function(files, job) {
      options(rxode2.cache.directory = job$cache_dir)
      for (f in files) source(f)
      vd_worker(job)
    },
    args = list(files = files, job = job),
    stdout = file.path(run_dir, "engine_stdout.log"),
    stderr = file.path(run_dir, "engine_stderr.log"),
    supervise = TRUE
  )
  list(proc = proc, run_dir = run_dir, type = "vd", started = Sys.time(), spec = spec)
}

vd_run_history <- function(cfg = APP_CONFIG) {
  d <- list.dirs(vd_runs_root(cfg), recursive = FALSE)
  d <- d[file.exists(file.path(d, "results.rds")) & file.exists(file.path(d, "spec.json"))]
  if (!length(d)) return(NULL)
  rows <- lapply(d, function(x) {
    s <- jsonlite::read_json(file.path(x, "spec.json"))
    data.frame(
      run_id = basename(x),
      finished = format(file.info(file.path(x, "results.rds"))$mtime, "%Y-%m-%d %H:%M"),
      label = if (is.null(s$label)) "" else s$label,
      group = vd_host_label(s$host),
      onset = sprintf("%g d%s", if (is.null(s$incub_median)) VD_SPEC$incubation$median else s$incub_median,
                      if (isFALSE(s$incub_vary)) " (fixed)" else ""),
      start = sprintf("day %g after onset", s$day_after_onset),
      course = sprintf("%g days", s$trt_len_days),
      patients = s$n,
      pbpk_profile = if (vd_spec_window_only(s))
        sprintf("none - %s, effect-anchored", drug_get(spec_vd_drug(s))$short)
        else pbpk_run_name(basename(s$pbpk_run_dir), cfg),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(out$finished, decreasing = TRUE), ]
}

# ---- what a stored profile says about itself, whatever engine made it ----------
#
# The outcome page needs four things from the PBPK profile it is driven by: the
# dose, the interval, the number of doses and the population. For a Simcyp run all
# four are in the spec, and that is how the page has always read them
# (`s$sub_dose`, `s$sub_tau * s$sub_ndoses / 24`, `s$population_file`). Another
# engine's spec deliberately carries none of them -- the protocol lives in its
# model file -- so reading the spec directly gave an empty treatment length and a
# profile the outcome layer could not use.
#
# Resolution order is the contract's (docs/pbpk_engine_contract.md section 6):
# the spec first, then the worker's read-back `applied` rows, then not stated.
# results.rds is tens of MB, so the answer is cached per run id and invalidated by
# the file's own mtime -- this is called from reactives that fire on every tick.
.pbpk_facts_cache <- new.env(parent = emptyenv())

pbpk_profile_facts <- function(id, cfg = APP_CONFIG) {
  d <- file.path(runs_root(cfg), id)
  sf <- file.path(d, "spec.json")
  if (!file.exists(sf)) return(NULL)
  rf <- file.path(d, "results.rds")
  key <- paste0(id, "|", as.character(file.info(rf)$mtime))
  if (!is.null(hit <- .pbpk_facts_cache[[key]])) return(hit)

  s <- jsonlite::read_json(sf)
  num <- function(x) if (is.null(x) || !length(x)) NA_real_ else suppressWarnings(as.numeric(x)[1])
  dose <- num(s$sub_dose); tau <- num(s$sub_tau); nd <- num(s$sub_ndoses)
  pop <- if (is.null(s$population_file) || !nzchar(as.character(s$population_file))) NA_character_
         else sub("\\.lbrz$", "", as.character(s$population_file))
  src <- "the run's own settings"

  if ((!is.finite(dose) || is.na(pop)) && file.exists(rf)) {
    r <- readRDS(rf)
    if (!is.finite(dose)) {
      from <- function(nm) {
        i <- which(as.character(r$applied$setting) == nm)
        if (!length(i)) NA_real_ else suppressWarnings(as.numeric(r$applied$engine_value[i[1]]))
      }
      dose <- from("dose_mg"); tau <- from("tau_h"); nd <- from("n_doses")
      src <- "read back out of the model file"
    }
    if (is.na(pop)) pop <- as.character(r$meta$population %||% NA_character_)
  }

  out <- list(
    dose_mg = dose, tau_h = tau, n_doses = nd,
    # treatment length in days, which is what the outcome model is given
    days = if (is.finite(nd) && is.finite(tau)) nd * tau / 24 else NA_real_,
    population = if (is.na(pop)) "not stated" else pop,
    # A Simcyp population is its file's name; an engine that builds its own states
    # a full sentence of what it drew (name, n, age band, sex split, seed). Both are
    # the right thing in a table or a tooltip, but only the first fits in a chip,
    # so the chip takes everything up to the first comma.
    population_short = if (is.na(pop)) "not stated" else sub(",.*$", "", pop),
    group = pbpk_group_of_spec(s),
    engine = spec_engine(s), source = src)
  .pbpk_facts_cache[[key]] <- out
  out
}

vd_host_label <- function(id) {
  ch <- vd_host_choices()
  if (id %in% ch) names(ch)[ch == id][1] else id
}

# Can this run's exposure drive the PD-VD model? The PD layer reads the "sub_inh"
# series, so a run that carries no antiviral exposure cannot, however good it is.
#
# Decided from the spec, not by opening results.rds: a Simcyp run always produces
# sub_inh, and for another engine the drug entry's declaration says which compound
# maps to which series. That keeps this cheap enough to call while building a
# selector, instead of reading every stored result.
spec_drives_pd <- function(spec) {
  if (identical(spec_engine(spec), PBPK_DEFAULT_ENGINE)) return(TRUE)
  tryCatch({
    decl <- drug_pbpk_model(drug_get(spec_drug(spec)), spec$workspace, spec_engine(spec))
    !is.null(decl) && "sub_inh" %in% drug_pbpk_model_series(decl)
  }, error = function(e) FALSE)
}

# PBPK profiles that can drive the PD-VD model: "Latest run" first, then named runs (newest first).
PBPK_LATEST <- "__latest__"
# The patient group a host's declared Simcyp population stands for. The viral
# dynamics model names a Simcyp population in its own JSON (`pbpk_population`),
# which is an engine-specific artefact sitting inside a scientific model file.
# Rather than rewrite those model files -- they are the record of what was fitted --
# that name is resolved to a patient group here, and matching happens on the group.
pbpk_group_of_population <- function(population) {
  if (is.null(population) || !nzchar(as.character(population))) return(NA_character_)
  want <- sub("\\.lbrz$", "", as.character(population))
  for (k in names(PBPK_PRESETS))
    if (identical(sub("\\.lbrz$", "", PBPK_PRESETS[[k]]$population), want)) return(k)
  NA_character_
}

# population: optional Simcyp population name (e.g. "Sim-Chinese Geriatric") to restrict the list to.
#
# Restriction is by PATIENT GROUP, so a run made on another engine's realisation of
# the same group qualifies. The original name match is kept alongside it and is
# tried first: a stored Simcyp run matches exactly as it always has, and the group
# rule can only ever add runs to the list, never remove one.
pbpk_history_for <- function(population = NULL, cfg = APP_CONFIG) {
  h <- run_history(cfg)
  if (is.null(h)) return(NULL)
  # Runs that cannot drive the PD layer are left out of this list only -- they are
  # still listed, loadable and plottable on the Runs page.
  keep <- vapply(h$run_id, function(id) {
    f <- file.path(runs_root(cfg), id, "spec.json")
    !file.exists(f) || spec_drives_pd(jsonlite::read_json(f))
  }, logical(1))
  h <- h[keep, , drop = FALSE]
  if (!nrow(h)) return(NULL)
  if (is.null(population)) return(h)
  want_group <- pbpk_group_of_population(population)
  keep_pop <- h$population == population
  keep_grp <- if (is.na(want_group)) rep(FALSE, nrow(h)) else vapply(h$run_id, function(id) {
    f <- file.path(runs_root(cfg), id, "spec.json")
    if (!file.exists(f)) return(FALSE)
    identical(pbpk_group_of_spec(jsonlite::read_json(f)), want_group)
  }, logical(1))
  h <- h[keep_pop | keep_grp, , drop = FALSE]
  if (nrow(h)) h else NULL
}
# v3: the profiles the interface offers -- those from the engine it shows.
# Deliberately a wrapper rather than a change to pbpk_history_for() itself,
# which scripts/regression_pksim_adapter.R calls and expects unfiltered.
# The stored profiles are untouched and still resolve by id.
#
# Both the list and the "latest" sentinel must go through this, or the two
# disagree: the selector would name a Simcyp run while PBPK_LATEST quietly
# resolved to a newer run from the other engine.
pbpk_history_ui <- function(population = NULL, cfg = APP_CONFIG) {
  h <- pbpk_history_for(population, cfg)
  if (is.null(h)) return(NULL)
  h <- h[!is.na(h$engine) & h$engine == pbpk_engine_label(PBPK_DEFAULT_ENGINE), , drop = FALSE]
  if (nrow(h)) h else NULL
}
pbpk_run_choices <- function(cfg = APP_CONFIG, with_latest = TRUE, population = NULL) {
  h <- pbpk_history_ui(population, cfg)
  if (is.null(h)) return(character())
  ch <- stats::setNames(h$run_id, h$name)
  lab <- if (is.null(population)) "Latest run" else "Latest matching run"
  if (with_latest) c(stats::setNames(PBPK_LATEST, paste0(lab, " (", h$name[1], ")")), ch) else ch
}
resolve_pbpk_run <- function(choice, cfg = APP_CONFIG, population = NULL) {
  # An explicit id is returned as given, so a stored run that names a profile
  # from the other engine still loads and still reproduces. Only the "latest"
  # sentinel is resolved, and it resolves within what the interface offers.
  if (!identical(choice, PBPK_LATEST)) return(choice)
  h <- pbpk_history_ui(population, cfg)
  if (is.null(h)) NULL else h$run_id[1]
}
# Tier 1 group -> PBPK preset used in the paper
HOST_PRESET <- c(HV = "HV", Geri = "Geri", DM = "GEN", CCI = "GEN", CKD = "CKD")
pbpk_run_name <- function(id, cfg = APP_CONFIG) {
  f <- file.path(runs_root(cfg), id, "name.txt")
  if (file.exists(f)) readLines(f, n = 1, warn = FALSE) else id
}

read_status <- function(run_dir) {
  f <- file.path(run_dir, "status.log")
  if (!file.exists(f)) return(character())
  readLines(f, warn = FALSE)
}

job_state <- function(job) {
  lines <- read_status(job$run_dir)
  last <- if (length(lines)) lines[length(lines)] else "Starting R worker"
  if (any(grepl(" DONE", lines))) return(list(state = "done", msg = last))
  if (any(grepl(" ERROR", lines))) return(list(state = "error", msg = sub("^.* ERROR ", "", last)))
  if (!job$proc$is_alive()) {
    err <- file.path(job$run_dir, "engine_stderr.log")
    tail_err <- if (file.exists(err)) paste(tail(readLines(err, warn = FALSE), 5), collapse = "\n") else ""
    return(list(state = "error", msg = paste("Worker exited unexpectedly.", tail_err)))
  }
  list(state = "running", msg = last)
}

# Seconds per subject measured from completed runs (falls back to config).
calibrated_sec_per_subject <- function(cfg = APP_CONFIG) {
  f <- list.files(runs_root(cfg), pattern = "^timing\\.csv$", recursive = TRUE, full.names = TRUE)
  if (!length(f)) return(cfg$sec_per_subject)
  t <- do.call(rbind, lapply(f, utils::read.csv))
  t <- t[t$n_sub >= 5, ]
  if (!nrow(t)) return(cfg$sec_per_subject)
  stats::median(t$sim_secs / t$n_sub)
}

record_timing <- function(res, run_dir) {
  # Only the reference engine's runs calibrate the reference engine's estimate.
  # A PK-Sim run is a different simulator on a different model; mixed into this
  # median it would distort every Simcyp estimate on the page. The n_sub >= 5
  # filter above no longer catches one either, now that a PK-Sim run can be a
  # population -- so this guard is doing the work on its own.
  if (is.null(res$meta$simcyp_r)) return(invisible(FALSE))
  utils::write.csv(data.frame(n_sub = res$meta$n_sub, sim_secs = res$meta$sim_secs),
                   file.path(run_dir, "timing.csv"), row.names = FALSE)
  invisible(TRUE)
}

# ---- readable PBPK profile names: Run<n>_<ddmmyyyy>_<population>_<regimen>_<days>days_<N>Subjs
POP_SHORT <- c("Sim-Chinese Healthy Volunteers" = "SimChineseHV", "Sim-Chinese Geriatric" = "SimChineseGeri",
               "Sim-Chinese" = "SimChinese", "Sim-Renal Impaired_Moderate" = "RenalModerate",
               "Sim-Renal Impaired_Mild" = "RenalMild", "Sim-Renal Impaired_Severe" = "RenalSevere",
               "Sim-Healthy Volunteers" = "HV", "Sim-Geriatric NEC" = "GeriatricNEC")

pbpk_profile_name <- function(n, spec, finished) {
  dr <- spec_drug(spec)
  # A non-Simcyp run has no dosing fields in its spec to name it after: the
  # protocol lives in its model file. Name it after the engine and the model
  # instead, so it is still identifiable in the list. When it built its own
  # virtual population, that population and its size are in the name too -- the
  # same two things a Simcyp run's name carries, and the only way to tell two
  # runs of one model over different populations apart in the list.
  if (!identical(spec_engine(spec), PBPK_DEFAULT_ENGINE)) {
    eng <- gsub("[^A-Za-z0-9]", "", pbpk_engine(spec_engine(spec))$short)
    mdl <- gsub("[^A-Za-z0-9]+", "", tools::file_path_sans_ext(basename(spec$workspace %||% "model")))
    base <- sprintf("Run%d_%s_%s_%s", n, format(finished, "%d%m%Y"), eng, substr(mdl, 1, 40))
    p <- spec[["pop"]]
    if (is.null(p)) return(base)
    return(sprintf("%s_%s_%dSubjs", base,
                   gsub("[^A-Za-z0-9]", "", as.character(p[["population"]])),
                   as.integer(p[["n"]])))
  }
  pop <- if (is.null(spec$population_file) || !nzchar(spec$population_file)) "WorkspacePop" else {
    p <- sub("\\.lbrz$", "", spec$population_file)
    if (p %in% names(POP_SHORT)) POP_SHORT[[p]] else gsub("[^A-Za-z0-9]", "", p)
  }
  freq <- switch(as.character(spec$sub_tau), "12" = "BID", "24" = "QD", "8" = "TID", paste0("q", spec$sub_tau, "h"))
  days <- spec$sub_ndoses * spec$sub_tau / 24
  drug_tok <- if (identical(dr, DEFAULT_DRUG)) "" else paste0(gsub("[^A-Za-z0-9]", "", drug_get(dr)$antiviral$name), "_")
  sprintf("Run%d_%s_%s%s_%gmg%s_%gdays_%dSubjs", n, format(finished, "%d%m%Y"), drug_tok, pop, spec$sub_dose, freq, days,
          as.integer(spec$n_trials * spec$n_per_trial))
}

# Give every finished PBPK run a permanent name (numbered in finishing order) stored in name.txt.
ensure_pbpk_names <- function(dirs) {
  fin <- file.info(file.path(dirs, "results.rds"))$mtime
  dirs <- dirs[order(fin)]; fin <- sort(fin)
  name_file <- file.path(dirs, "name.txt")
  have <- file.exists(name_file)
  nums <- vapply(seq_along(dirs), function(i) if (have[i])
    suppressWarnings(as.integer(sub("^Run(\\d+)_.*$", "\\1", readLines(name_file[i], n = 1, warn = FALSE)))) else NA_integer_, 1L)
  nxt <- max(c(0L, nums), na.rm = TRUE)
  for (i in which(!have)) {
    nxt <- nxt + 1L
    s <- jsonlite::read_json(file.path(dirs[i], "spec.json"))
    writeLines(pbpk_profile_name(nxt, s, fin[i]), name_file[i])
  }
}

delete_run <- function(root, id) {
  d <- file.path(root, id)
  if (!nzchar(id) || !dir.exists(d) || normalizePath(dirname(d)) != normalizePath(root)) return(FALSE)
  unlink(d, recursive = TRUE) == 0
}

run_history <- function(cfg = APP_CONFIG) {
  d <- list.dirs(runs_root(cfg), recursive = FALSE)
  d <- d[file.exists(file.path(d, "results.rds")) & file.exists(file.path(d, "spec.json"))]
  if (!length(d)) return(NULL)
  ensure_pbpk_names(d)
  rows <- lapply(d, function(x) {
    s <- jsonlite::read_json(file.path(x, "spec.json"))
    tm <- file.info(file.path(x, "results.rds"))$mtime
    # A non-Simcyp spec carries no population or dosing fields: that engine's model
    # file holds its own protocol and individual. Every column has to survive their
    # absence, or one such run empties the whole Runs table.
    sim <- identical(spec_engine(s), PBPK_DEFAULT_ENGINE)
    regimen <- function(dose, tau, n) {
      if (!sim || is.null(dose) || is.null(tau) || is.null(n)) "(in the model file)"
      else sprintf("%g mg q%gh x%d", dose, tau, n)
    }
    data.frame(
      name = readLines(file.path(x, "name.txt"), n = 1, warn = FALSE),
      drug = drug_get(spec_drug(s))$short,
      engine = pbpk_engine_label(spec_engine(s)),
      run_id = basename(x),
      finished = format(tm, "%Y-%m-%d %H:%M"),
      label = if (is.null(s$label)) "" else s$label,
      workspace = basename(s$workspace),
      # A non-reference engine that built its own virtual population states it
      # here like any other run: that is a population chosen on this page, not
      # one that came with the model file, and the two must not read alike.
      population = if (!sim) (if (is.null(s[["pop"]])) "(in the model file)"
                              else as.character(s[["pop"]][["population"]]))
        else if (is.null(s$population_file) || !nzchar(s$population_file)) "(workspace)"
        else sub("\\.lbrz$", "", s$population_file),
      subjects = if (sim && !is.null(s$n_trials)) s$n_trials * s$n_per_trial
                 else if (!sim && !is.null(s[["pop"]])) as.integer(s[["pop"]][["n"]])
                 else NA_integer_,
      NMV = regimen(s$sub_dose, s$sub_tau, s$sub_ndoses),
      RTV = regimen(s$inh_dose, s$inh_tau, s$inh_ndoses),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(out$finished, decreasing = TRUE), ]
}
