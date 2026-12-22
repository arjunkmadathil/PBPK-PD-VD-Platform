# ---------------------------------------------------------------------------
# Drives the PBPK-PD-VD model with the validation PBPK runs and prints the
# outcomes next to the trends reported in the paper. No Simcyp needed.
#
#   source("scripts/compare_with_paper.R")
# ---------------------------------------------------------------------------
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
source("R/config.R"); source("R/vd_spec.R"); source("R/vd_engine.R"); source("R/jobs.R")

h <- run_history(); h <- h[grepl("^validation", h$label), ]
print(h[, c("run_id", "label", "population", "subjects", "NMV")])
pk_of <- function(lbl) {
  id <- h$run_id[h$label == lbl][1]
  if (is.na(id)) stop("Missing PBPK run '", lbl, "' - run scripts/run_validation_pbpk.R first.")
  res <- readRDS(file.path(runs_root(), id, "results.rds"))
  list(pk = vd_pk_from_pbpk(res), days = res$spec$sub_ndoses * res$spec$sub_tau / 24)
}
model <- vd_build_model()
N <- 2000
row <- function(tag, host, p, day) {
  r <- vd_simulate(N, host, p$pk, day, p$days, draws_dir = APP_CONFIG$draws_dir, seed = 11, model = model)
  s <- vd_summary(r$subjects)
  data.frame(scenario = tag, group = host, start_day = day, course_d = p$days, rebound_pct = round(s$rebound_pct, 1),
             dV_med = round(s$dV_median, 2), vl_eot = round(s$vl_eot_median, 2),
             suppression = round(s$suppression_median), ttn_med = round(s$ttn_median, 1))
}
hv5 <- pk_of("validation HV"); geri5 <- pk_of("validation older adults")
hv7 <- pk_of("validation HV · 7 days"); hv10 <- pk_of("validation HV · 10 days")

cat("\n== 1. Treatment start (paper Fig S2: rebound falls with later start)\n")
print(do.call(rbind, lapply(0:5, function(d) row("HV 5 d", "HV", hv5, d))), row.names = FALSE)

cat("\n== 2. Course length, start day 3 (paper Fig 2: ~10-20% at 5 d -> <=1% from 7 d)\n")
print(rbind(row("HV 5 d", "HV", hv5, 3), row("HV 7 d", "HV", hv7, 3), row("HV 10 d", "HV", hv10, 3)), row.names = FALSE)

cat("\n== 3. Subgroups, 5 d, start day 3 (paper Fig 2: HV 14%, older adults 18%)\n")
print(rbind(row("HV PK", "HV", hv5, 3), row("Geri PK", "Geri", geri5, 3)), row.names = FALSE)

cat("\n== 4. Phenotypes on HV PK, 5 d, start day 3 (paper: G1-G2 lowest, G5-G6 highest)\n")
print(do.call(rbind, lapply(paste0("G", 1:6), function(g) row("HV PK", g, hv5, 3))), row.names = FALSE)

cat("\n== 5. Exposure vs Table S4 (Cmax median: HV 9209 nM, older adults 11451 nM)\n")
cm <- function(p) median(sapply(p$pk$profiles, function(x) max(x$C_nM)))
cat(sprintf("HV %.0f nM · older adults %.0f nM\n", cm(hv5), cm(geri5)))
