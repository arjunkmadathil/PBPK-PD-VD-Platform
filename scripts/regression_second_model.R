# Regression test for the second VD equation class (plan phase B3).
# Asserts that the reference model is untouched by the generalisation, and that the
# Zhang et al. 2023 TCLE + immune-clearance entry loads, solves and behaves as its
# published equations require.
#   Rscript scripts/regression_second_model.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }

cat("\n== 1. the reference model is still the default and still exact ==\n")
ok(identical(VD_SPEC$id, "ng_reference"), "VD_SPEC is still ng_reference")
ok(identical(VD_SPEC$version, "2026-11-18 (scripts-matched)"), "its version string is unchanged")
# The two DisCoVeRy entries were parked with remdesivir on 2026-12-05
# (parked/remdesivir/models/); they are registered again as soon as they are moved back.
ok(setequal(vd_model_ids(),
            c("ng_reference", "zhang_tcle_immune",
              if (dir.exists(file.path("models", "discovery_vk")))
                c("discovery_vk", "discovery_vk_highvl"))),
   sprintf("every expected model is registered (%s)", paste(vd_model_ids(), collapse = ", ")))
ok(identical(vd_model_ids()[1], "ng_reference"), "the reference model still sorts first")

vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs), sprintf("stored run ids: %d of %d reproduce", n_ok, length(vdirs)))

meta <- do.call(rbind, lapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  if (identical(s$mode, "explore") || is.null(s$n) || is.null(s$host)) return(NULL)
  data.frame(dir = x, host = s$host, n = as.integer(s$n), stringsAsFactors = FALSE)
}))
meta <- meta[order(meta$host, meta$n), ]
pick <- meta[!duplicated(meta$host) & meta$n <= 100, ]
for (r in seq_len(nrow(pick))) {
  old <- readRDS(file.path(pick$dir[r], "results.rds")); s <- old$spec
  pk <- vd_pk_from_pbpk(readRDS(file.path(s$pbpk_run_dir, "results.rds")),
                        APP_CONFIG$conc_unit, mw = drug_pd(drug_get("paxlovid"))$MW)
  inc_med <- if (is.null(s$incub_median)) VD_SPEC$incubation$median else s$incub_median
  inc_var <- if (is.null(s$incub_vary)) TRUE else isTRUE(s$incub_vary)
  new <- vd_simulate(s$n, s$host, pk, s$day_after_onset, s$trt_len_days, draws_dir = ".",
                     seed = s$seed, incub_median = inc_med, incub_vary = inc_var)
  ok(identical(old$subjects, new$subjects) && identical(old$bands, new$bands),
     sprintf("%s (n = %d): subjects table and bands bit-identical", s$host, s$n))
}

cat("\n== 2. the Zhang entry loads with its published values ==\n")
z <- vd_load_model("zhang_tcle_immune")
ok(identical(z$class, "tcle_immune"), "class is tcle_immune")
ok(identical(z$pd_target, "infection"), "PD target is infection, not production")
ok(z$params$R0 == 13.74 && z$params$delta == 1.04 && z$params$c_v == 20 && z$params$k == 3,
   "Table 3 fixed-c,k values loaded (R0 13.74, delta 1.04, c 20, k 3)")
ok(z$params$rho == 6000 && z$params$T0 == 133000 && z$params$dFe == 0.4,
   "fixed values loaded (rho 6000, T0 1.33e5, dF 0.4)")
ok(abs(z$lod - 1.4919) < 1e-6, "LOD is the paper's Ct 40 converted to log10 copies/mL")
ok(z$time_max == 28, "horizon is 28 days (the paper's simulation window)")
ok(is.null(z$control) && is.null(z$kappa), "it carries none of the reference model's latent block")
ok(nrow(z$phenotypes) == 0, "it has no Owens phenotypes")
ok(identical(names(z$hosts), "typical"), "it has a single typical-patient group")
ok(identical(names(z$hosts$typical$state0), c("Tc", "I1", "I2", "V", "Fi")) &&
   isTRUE(all.equal(unname(z$hosts$typical$state0), c(133000, 0, 1/30, 23.33, 0))),
   "its own compartments survive loading (Tc, I1, I2, V, Fi)")

cat("\n== 3. beta is derived from the paper's own R0 definition ==\n")
p <- z$params
beta <- p$R0 * p$delta * p$c_v / (p$T0 * (p$rho - p$R0 * p$delta))
tp <- vd_sample_typical(3, z)
ok(isTRUE(all.equal(tp$beta[1], beta)), sprintf("beta = R0*delta*c / (T0*(rho - R0*delta)) = %.3e", beta))
ok(all(tp$beta == tp$beta[1]) && nrow(tp) == 3, "every subject gets the same typical value")
r0_back <- p$rho * beta * p$T0 / (p$delta * (p$c_v + beta * p$T0))
ok(abs(r0_back - p$R0) < 1e-9, sprintf("back-calculating R0 from beta returns %.4f", r0_back))

cat("\n== 4. it solves, and the antiviral acts on infection ==\n")
pruns <- list.dirs(runs_root(), recursive = FALSE)
pruns <- pruns[file.exists(file.path(pruns, "results.rds"))]
pk <- vd_pk_from_pbpk(readRDS(file.path(pruns[1], "results.rds")), APP_CONFIG$conc_unit, mw = 499.5)
mk <- function(eps) list(id = "eff", label = "test", anchor = "effect", target = "infection",
                         epsilon = eps, epsilon_iiv_sd = NA_real_, MW = 499.5,
                         evidence = "literature")
# Time 0 is CONTACT in this model and its viral peak is at about day 4, so treatment
# has to start before then to do anything. incub is fixed so t_trt = start exactly.
run <- function(eps, start = 1, len = 10) vd_simulate(5, "typical", pk, 0, len, seed = 4,
                                                      spec = z, pd_set = mk(eps),
                                                      incub_median = start, incub_vary = FALSE)
r0 <- run(1e-9); r90 <- run(0.9)
ok(all(is.finite(r0$subjects$vl_eot)), "the model solves and returns finite viral loads")
ok("effinf" %in% names(r0$subjects), "the antiviral efficacy is reported per subject")
ok(identical(r0$subjects$vl_eot, run(1e-9)$subjects$vl_eot), "runs are reproducible")
ok(nrow(r0$bands) == length(seq(0, z$time_max, by = z$hosts$typical$dt)),
   "the quantile bands span this model's own 28-day horizon")
# NOTE: viral load at a FIXED time is deliberately not asserted to fall with efficacy.
# Blocking infection delays the peak, so a later read-out can be higher, not lower.
# The paper reports the same: "higher efficacy of the therapy being associated to a
# later peak". Peak height and AUC are the metrics that behave monotonically here.

cat("\n== 4b. it reproduces the paper's own simulation numbers ==\n")
mm <- vd_build_model_tcle_immune()
bb <- z$params$R0 * z$params$delta * z$params$c_v /
      (z$params$T0 * (z$params$rho - z$params$R0 * z$params$delta))
tg <- seq(0, 28, by = 0.01)
solve_paper <- function(e, t0) {
  pp <- data.frame(id = 1, beta = bb, k = z$params$k, delta = z$params$delta,
                   rho = z$params$rho, c_v = z$params$c_v, phiI = z$params$phiI,
                   fhalf = z$params$fhalf, dFe = z$params$dFe, effinf = e)
  ev <- data.frame(id = 1, time = tg, evid = 0L, trt_on = as.numeric(tg >= t0))
  rxode2::rxSolve(mm, params = pp, events = ev, inits = z$hosts$typical$state0,
                  covsInterpolation = "locf", rtol = 1e-8, atol = 1e-10,
                  returnType = "data.frame")
}
aucv <- function(s) sum(diff(s$time) * utils::head(s$V, -1))
ctl <- solve_paper(0, 1e9); a_ctl <- aucv(ctl)
ok(abs(a_ctl - 3.9e7) / 3.9e7 < 0.10,
   sprintf("control viral-load AUC over 28 d is %.2e; the paper reports 3.9e7", a_ctl))
a_late <- aucv(solve_paper(0.9, 5))
ok(abs(a_late - 3.7e7) / 3.7e7 < 0.10,
   sprintf("90%% efficacy started late gives %.2e; the paper reports 3.7e7", a_late))
ok((1 - a_late / a_ctl) < 0.05,
   "starting after day 4 changes almost nothing, as the paper states")
a_early <- aucv(solve_paper(0.9, 1))
ok((1 - a_early / a_ctl) > 0.5,
   sprintf("90%% efficacy from day 1 cuts AUC by %.0f%% (the paper reports 69.9%% for its covariate model)",
           100 * (1 - a_early / a_ctl)))

pk_of <- function(e) { s <- solve_paper(e, 1); c(peak = max(s$VLog), when = s$time[which.max(s$VLog)]) }
p0 <- pk_of(0); p50 <- pk_of(0.5); p90 <- pk_of(0.9)
ok(p0[["peak"]] > p50[["peak"]] && p50[["peak"]] > p90[["peak"]],
   sprintf("peak viral load falls with efficacy (%.2f > %.2f > %.2f)",
           p0[["peak"]], p50[["peak"]], p90[["peak"]]))
ok(p0[["when"]] < p50[["when"]] && p50[["when"]] < p90[["when"]],
   sprintf("the peak moves later with efficacy (day %.2f < %.2f < %.2f), as the paper reports",
           p0[["when"]], p50[["when"]], p90[["when"]]))

cat("\n== 5. the registry refuses what it cannot do ==\n")
msg <- tryCatch({ vd_builder_for(z, "exposure"); "" }, error = function(e) conditionMessage(e))
ok(grepl("no exposure-anchored form", msg),
   "an exposure-anchored PD set is refused for this class rather than silently mis-simulated")
bad <- z; bad$class <- "nope"
ok(grepl("No equations are registered", tryCatch({ vd_builder_for(bad, "effect"); "" },
                                                 error = function(e) conditionMessage(e))),
   "an unknown class still fails clearly")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
