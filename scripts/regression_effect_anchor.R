# Regression test for the effect-anchored PD path (plan phase A2).
# Asserts that the exposure-anchored reference path is bit-identical to before,
# that a stored outcome run still reproduces, and that an effect-anchored set
# behaves as its definition requires (no concentration-effect relationship).
#   Rscript scripts/regression_effect_anchor.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }

# a PBPK run to take PK from
pruns <- list.dirs(runs_root(), recursive = FALSE)
pruns <- pruns[file.exists(file.path(pruns, "results.rds"))]
pres <- readRDS(file.path(pruns[1], "results.rds"))
pk <- vd_pk_from_pbpk(pres, APP_CONFIG$conc_unit, mw = drug_pd(drug_get("paxlovid"))$MW)
cat(sprintf("PK from %s (%d profiles)\n", basename(pruns[1]), length(pk$profiles)))

N <- 40L

cat("\n== 1. the exposure-anchored reference path is untouched ==\n")
a <- vd_simulate(N, "HV", pk, 3, 5, seed = 7)                                   # as before A2
b <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = drug_pd_set(drug_get("paxlovid")))
ok(identical(a$subjects, b$subjects), "passing the exposure-anchored set changes nothing")
ok(identical(a$bands, b$bands), "bands identical too")

cat("\n== 2. a stored outcome run still reproduces ==\n")
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
sizes <- vapply(vdirs, function(x) { s <- readRDS(file.path(x, "results.rds"))$spec
  if (identical(s$mode, "explore") || is.null(s$n)) NA_integer_ else as.integer(s$n) }, integer(1))
pick <- vdirs[which.min(sizes)]
old <- readRDS(file.path(pick, "results.rds")); s <- old$spec
cat(sprintf("  re-running %s (host %s, n = %d)\n", basename(pick), s$host, s$n))
pk2 <- vd_pk_from_pbpk(readRDS(file.path(s$pbpk_run_dir, "results.rds")),
                       APP_CONFIG$conc_unit, mw = drug_pd(drug_get("paxlovid"))$MW)
inc_med <- if (is.null(s$incub_median)) VD_SPEC$incubation$median else s$incub_median
inc_var <- if (is.null(s$incub_vary)) TRUE else isTRUE(s$incub_vary)
new <- vd_simulate(s$n, s$host, pk2, s$day_after_onset, s$trt_len_days, draws_dir = ".",
                   seed = s$seed, incub_median = inc_med, incub_vary = inc_var)
so <- vd_summary(old$subjects); sn <- vd_summary(new$subjects)
ok(isTRUE(all.equal(so, sn)), sprintf("summary identical (rebound %.2f%% vs %.2f%%)",
                                      so$rebound_pct, sn$rebound_pct))
ok(identical(old$subjects$vl_eot, new$subjects$vl_eot), "per-subject VL at end of treatment identical")

cat("\n== 3. effect-anchored set ==\n")
mk_eff <- function(eps, sd = NA_real_)
  list(id = "eff", label = "test effect set", anchor = "effect", target = "production",
       epsilon = eps, epsilon_iiv_sd = sd, epsilon_iiv_scale = "logit",
       MW = 499.5, evidence = "clinically_fitted")

r52 <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(0.52))
ok("eps" %in% names(r52$subjects), "subjects table reports eps")
ok(all(r52$subjects$eps == 0.52), "eps is the set's value for every subject (no IIV requested)")
ok(all(is.na(r52$subjects$prf)), "prf is NA: it has no meaning for an effect-anchored set")

r00 <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(1e-9))
r90 <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(0.90))
m <- function(r) stats::median(r$subjects$vl_eot)
ok(m(r00) > m(r52) && m(r52) > m(r90),
   sprintf("more effect -> lower VL at end of treatment (%.2f > %.2f > %.2f)", m(r00), m(r52), m(r90)))
ok(stats::median(r00$subjects$suppression) < stats::median(r90$subjects$suppression),
   "suppression increases with eps")

cat("\n== 4. the defining property: exposure does not drive an effect-anchored run ==\n")
r52_hi <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(0.52), exposure_mult = 10)
r52_lo <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(0.52), exposure_mult = 0.1)
ok(identical(r52$subjects$vl_eot, r52_hi$subjects$vl_eot) &&
   identical(r52$subjects$vl_eot, r52_lo$subjects$vl_eot),
   "10x and 0.1x exposure give identical results (no concentration-effect term)")
# the same scaling DOES move the exposure-anchored reference, so the test above means something
e_hi <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, exposure_mult = 0.1)
ok(!identical(a$subjects$vl_eot, e_hi$subjects$vl_eot),
   "control: exposure scaling does move the exposure-anchored path")

cat("\n== 5. treatment window and IIV ==\n")
early <- vd_simulate(N, "HV", pk, 1, 5, seed = 7, pd_set = mk_eff(0.52))
late  <- vd_simulate(N, "HV", pk, 5, 5, seed = 7, pd_set = mk_eff(0.52))
ok(!identical(early$subjects$vl_eot, late$subjects$vl_eot),
   "treatment start time still matters (trt_on window is active)")
long <- vd_simulate(N, "HV", pk, 3, 10, seed = 7, pd_set = mk_eff(0.52))
ok(!identical(r52$subjects$vl_eot, long$subjects$vl_eot), "treatment length still matters")

riiv <- vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(0.52, sd = 0.77))
ok(stats::sd(riiv$subjects$eps) > 0, "IIV on eps produces a spread")
ok(all(riiv$subjects$eps > 0 & riiv$subjects$eps < 1), "logit-scale draws stay inside (0, 1)")
ok(abs(stats::median(riiv$subjects$eps) - 0.52) < 0.12, "median eps stays near the set value")
ok(identical(r52$subjects$incub, riiv$subjects$incub),
   "the eps draw does not disturb the incubation stream")

bad <- tryCatch({ vd_simulate(N, "HV", pk, 3, 5, seed = 7, pd_set = mk_eff(NA_real_)); "no error" },
                error = function(e) conditionMessage(e))
ok(grepl("no epsilon", bad), "an effect set without epsilon fails loudly")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
