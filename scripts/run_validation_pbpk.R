# ---------------------------------------------------------------------------
# Live Simcyp PBPK runs used to validate the PBPK-PD-VD layer.
# Run from the app folder once no other Simcyp simulation is running
# (the Desktop licence allows one simulation at a time).
#
#   setwd("path/to/pbpk-pd-vd-platform")
#   source("scripts/run_validation_pbpk.R")
#
# Runs are stored in runs/ exactly as the app stores them, so they also appear in
# PBPK model -> Runs and as drug-exposure choices on the PBPK-PD-VD page.
# ---------------------------------------------------------------------------
source("R/config.R"); source("R/vd_spec.R"); source("R/jobs.R")
source(file.path(getwd(), "R", "sim_worker.R"))
proj <- getwd()

N_TRIALS <- 4L; N_PER_TRIAL <- 50L     # 200 subjects per run (~12 min each)

base <- list(
  workspace = unname(list_workspaces()[1]), population_file = "", label = "validation",
  n_trials = N_TRIALS, n_per_trial = N_PER_TRIAL, seed = 1L, age_min = 20, age_max = 64, prop_female = 0.5,
  sub_dose = 300, sub_tau = 12, sub_ndoses = 10L, inh_dose = 100, inh_tau = 12, inh_ndoses = 10L,
  duration = 156
)
hv <- apply_preset(base, "HV");     hv$label <- "validation HV"
geri <- apply_preset(base, "Geri"); geri$label <- "validation older adults"
specs <- list(hv, geri, derive_regimen(hv, "d7"), derive_regimen(hv, "d10"))

for (s in specs) {
  id <- run_id_for(s)
  d <- file.path(runs_root(), id)
  if (file.exists(file.path(d, "results.rds"))) { message("Already stored: ", s$label, " (", id, ")"); next }
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  unlink(file.path(d, c("status.log", "error.txt")))
  jsonlite::write_json(s, file.path(d, "spec.json"), auto_unbox = TRUE, pretty = TRUE)
  message(format(Sys.time(), "%H:%M"), "  Running: ", s$label, " (", id, ")")
  job <- list(type = "simulate", wksz = normalizePath(s$workspace), run_dir = normalizePath(d), cfg = APP_CONFIG, spec = s)
  ok <- simcyp_worker(job)
  setwd(proj)                                   # the worker switches to the run folder
  if (isTRUE(ok)) {
    res <- readRDS(file.path(d, "results.rds")); record_timing(res, d)
    message(format(Sys.time(), "%H:%M"), "  Done in ", round(res$meta$sim_secs), " s")
  } else {
    msg <- readLines(file.path(d, "error.txt"))
    message("  FAILED: ", msg)
    if (grepl("licen", msg, ignore.case = TRUE)) stop("Licence not available - is another Simcyp simulation running?")
  }
}
message("Validation PBPK runs finished.")
