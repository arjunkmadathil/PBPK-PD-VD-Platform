# Regression test for the VD model registry (plan phase B1).
# Asserts that VD_SPEC loaded from models/ng_reference/model.json is numerically
# identical to the hard-coded specification it replaced, that the run-id hash is
# unchanged, and that a stored outcome run still reproduces exactly.
#   Rscript scripts/regression_vd_registry.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }

# The specification exactly as it was written in R before the registry existed.
OLD <- local({
  bounds <- list(m = log(c(25, 60)), tau = log(c(7, 12)), prf = log(c(30, 80)))
  list(
    version = "2026-11-18 (scripts-matched)",
    control = list(tBeta = -18, tPi = 8.3, tPhi = -12.5, tRho = -3.6,
                   delta = 1.24, m_acq = 4.95, tau_acq = 9.84, ke = 4, c = 15),
    omega_vd_sd = c(eta.pi = 0.20),
    pd = list(Emax = 0.999, IC50_nM = 43.6, hill = 3.16, MW = 499.5),
    bounds = bounds,
    typical = c(m_acq = 25.1, tau_acq = 11.95, prf = 79.3),
    latent0 = c(pM = .latent_centre(25.1, bounds$m),
                pTau = .latent_centre(11.95, bounds$tau),
                pPrf = .latent_centre(79.3, bounds$prf)),
    omega_imm_var = c(eta.m = 0.96056, eta.tau = 0.32781),
    kappa = 0.5,
    incubation = list(median = 4, sdlog = 0.35),
    lod = 1.26, rebound_threshold = 1.0, ttn_need_days = 2, time_max = 22
  )
})

cat("\n== 1. every value the engine reads is identical to the hard-coded spec ==\n")
for (k in names(OLD)) {
  ok(identical(VD_SPEC[[k]], OLD[[k]]), sprintf("VD_SPEC$%s identical", k))
}
ok(identical(digest::digest(VD_SPEC[names(OLD)], algo = "sha1"),
             digest::digest(OLD, algo = "sha1")), "sha1 over all of them matches")
ok(identical(VD_SPEC$version, "2026-11-18 (scripts-matched)"),
   "version string unchanged (it is hashed into every outcome run id)")
ok(length(VD_SPEC$notes) == 8 && is.character(VD_SPEC$notes), "the 8 model notes load as a character vector")

cat("\n== 1b. patient groups and phenotypes are identical too (B2) ==\n")
# `params` and `params_iiv` are the per-group parameter overrides added for the
# DisCoVeRy entry, which is age-stratified on delta. The reference model's groups
# carry neither, and they are pinned here as present-but-NULL for the same reason
# `draws` is: a dropped element would change what vd_sample_typical() reads.
OLD_HOSTS <- list(
  HV   = list(label = "Healthy adults (20–64 y)", type = "treated", draws = NULL, tau_mult = 1,
              state0 = c(S = 1e7, R = 0, IE = 1e-6, IP = 0, V = 97), dt = 0.1,
              params = NULL, params_iiv = NULL,
              pbpk_population = "Sim-Chinese Healthy Volunteers", script = "14.BEST7 / 8.BEST7"),
  Geri = list(label = "Older adults (≥65 y)", type = "treated", draws = "Geri_effect_draws.rds", tau_mult = 1,
              state0 = c(S = 1e7, R = 0, IE = 5, IP = 5, V = 97), dt = 0.05,
              params = NULL, params_iiv = NULL,
              pbpk_population = "Sim-Chinese Geriatric", script = "10.BEST6 Geri"),
  DM   = list(label = "Diabetes mellitus", type = "treated", draws = "DM_effect_draws.rds", tau_mult = 1,
              state0 = c(S = 1e7, R = 0, IE = 5, IP = 5, V = 97), dt = 0.05,
              params = NULL, params_iiv = NULL,
              pbpk_population = "Sim-Chinese", script = "12.BEST6 DM"),
  CCI  = list(label = "Charlson index ≥5", type = "treated", draws = "CCI_effect_draws.rds", tau_mult = 1,
              state0 = c(S = 1e7, R = 0, IE = 5, IP = 5, V = 97), dt = 0.05,
              params = NULL, params_iiv = NULL,
              pbpk_population = "Sim-Chinese", script = "as DM (no CCI script supplied)"),
  CKD  = list(label = "Moderate chronic kidney disease", type = "treated", draws = "CKD_effect_draws.rds", tau_mult = 1.1,
              state0 = c(S = 1e7, R = 0, IE = 5, IP = 5, V = 97), dt = 0.05,
              params = NULL, params_iiv = NULL,
              pbpk_population = "Sim-Renal Impaired_Moderate", script = "11.BEST6 CKD")
)
OLD_PHENO <- data.frame(
  id    = paste0("G", 1:6),
  label = c("G1 · low peak, early clearance", "G2 · higher peak, early clearance",
            "G3 · late peak, late clearance", "G4 · high peak",
            "G5 · late low peak, late clearance", "G6 · high peak, late clearance"),
  beta = c(0.8, 1.2, 0.8, 1.6, 0.6, 1.4), pi_rate = c(0.6, 1.3, 1.1, 1.7, 0.7, 1.5),
  phi  = c(2.0, 1.0, 0.7, 0.8, 1.0, 0.9), delta   = c(1.0, 1.0, 1.0, 1.0, 0.9, 1.0),
  m_acq = c(1.2, 1.3, 1.0, 1.1, 0.7, 1.4), tau_acq = c(0.7, 0.8, 1.2, 1.0, 1.6, 1.5),
  stringsAsFactors = FALSE
)
OLD_PHENO_SD <- c(beta = 0.20, pi_rate = 0.25, phi = 0.20, delta = 0.20, m_acq = 0.25, tau_acq = 0.25)
OLD_PHENO_SET <- list(state0 = c(S = 1e7, R = 0, IE = 5, IP = 5, V = 97), dt = 0.05,
                      script = "4.BEST7 / 8.BEST6 Owens")

ok(identical(VD_HOSTS, OLD_HOSTS), "VD_HOSTS identical (names, order and every field)")
ok(identical(names(VD_HOSTS), c("HV", "Geri", "DM", "CCI", "CKD")), "host order preserved (it drives the UI list)")
ok(is.null(VD_HOSTS$HV$draws) && "draws" %in% names(VD_HOSTS$HV),
   "HV keeps a present-but-NULL `draws` (a dropped element would change vd_sample_params)")
ok(identical(VD_PHENOTYPES, OLD_PHENO), "VD_PHENOTYPES identical as a data.frame")
ok(identical(VD_PHENO_IIV_SD, OLD_PHENO_SD), "VD_PHENO_IIV_SD identical")
ok(identical(VD_PHENO_SETTINGS, OLD_PHENO_SET), "VD_PHENO_SETTINGS identical")
ok(identical(vd_host_choices(), {
     c(stats::setNames(names(OLD_HOSTS), vapply(OLD_HOSTS, `[[`, "", "label")),
       stats::setNames(OLD_PHENO$id, paste("Phenotype", OLD_PHENO$label)))
   }), "vd_host_choices() unchanged")

cat("\n== 2. registry plumbing ==\n")
ok(identical(vd_model_ids()[1], "ng_reference"), "ng_reference is registered and sorts first")
ok(identical(VD_SPEC$class, "rtcl_acq"), "it declares the rtcl_acq equation class")
ok(identical(VD_SPEC$pathogen, "SARS-CoV-2"), "pathogen recorded")
ok(all(c("refractory", "acquired_immunity", "production") %in% VD_SPEC$processes),
   "processes recorded (PD target compatibility depends on these)")
ok(identical(body(vd_builder_for(VD_SPEC, "exposure")), body(vd_build_model)),
   "the exposure builder resolves to vd_build_model()")
ok(identical(body(vd_builder_for(VD_SPEC, "effect")), body(vd_build_model_effect)),
   "the effect builder resolves to vd_build_model_effect()")
bad <- VD_SPEC; bad$class <- "not_a_class"
ok(grepl("No equations are registered", tryCatch({ vd_builder_for(bad); "" },
                                                  error = function(e) conditionMessage(e))),
   "an unknown class fails with a clear message")
ok(dir.exists(vd_models_dir()), "the models folder resolves")

cat("\n== 3. stored run ids are unaffected ==\n")
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs), sprintf("outcome runs reproducing their id: %d of %d", n_ok, length(vdirs)))

cat("\n== 4. stored outcome runs reproduce exactly, one per patient group ==\n")
meta <- do.call(rbind, lapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  if (identical(s$mode, "explore") || is.null(s$n) || is.null(s$host)) return(NULL)
  data.frame(dir = x, host = s$host, n = as.integer(s$n), stringsAsFactors = FALSE)
}))
# the smallest stored run for each group, so clinical subgroups (posterior draws,
# tau_mult) and Owens phenotypes (cluster multipliers) are all exercised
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
  lbl <- sprintf("%s (n = %d, %s)", s$host, s$n, basename(pick$dir[r]))
  ok(isTRUE(all.equal(vd_summary(old$subjects), vd_summary(new$subjects))) &&
     identical(old$subjects$vl_eot, new$subjects$vl_eot) &&
     identical(old$subjects$ttn, new$subjects$ttn) &&
     identical(old$bands, new$bands),
     sprintf("%s: summary, per-subject values and band matrix all identical", lbl))
}
ok(nrow(pick) >= 4, sprintf("covered %d patient groups", nrow(pick)))

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
