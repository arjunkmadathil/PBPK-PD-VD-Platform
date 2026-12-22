# Regression test for the compatibility rules and model selection (plan phase C).
# Asserts that an invalid combination is refused, that the warnings a user must see
# are produced, and that selecting a model keeps stored run ids valid.
#   Rscript scripts/regression_compatibility.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }
has <- function(items, level, pattern)
  any(vapply(items, function(i) identical(i$level, level) && grepl(pattern, i$text, ignore.case = TRUE), logical(1)))

ref <- VD_SPEC
zh  <- vd_load_model("zhang_tcle_immune")
pax <- drug_get("paxlovid")
rit <- drug_get("ritonavir")
pd_prod <- drug_pd_set(pax)                     # exposure-anchored, acts on production
pd_inf  <- list(id = "inf", label = "infection blocker", anchor = "effect", target = "infection",
                epsilon = 0.9, MW = 499.5, evidence = "literature", cohort = zh$cohort)

cat("\n== 1. rule 1: the drug must act on the process the model applies it to ==\n")
ok(vd_compat_ok(vd_compat(ref, pd_prod, "HV", pax)),
   "production-acting PD set with the reference model is allowed")
bad <- vd_compat(zh, pd_prod, "typical", pax)
ok(!vd_compat_ok(bad), "the same PD set with the Zhang model is REFUSED")
ok(has(bad, "error", "acts on production.*applies the antiviral to infection"),
   "the refusal names both processes")
ok(vd_compat_ok(vd_compat(zh, pd_inf, "typical", pax)),
   "an infection-acting PD set with the Zhang model is allowed")
ok(!vd_compat_ok(vd_compat(ref, pd_inf, "HV", pax)),
   "and an infection-acting set with the reference model is refused")

cat("\n== 2. rule 2: prf does not transfer between models ==\n")
pd_prod_on_zhang <- pd_prod; pd_prod_on_zhang$target <- "infection"   # isolate the prf rule
w <- vd_compat(zh, pd_prod_on_zhang, "typical", pax)
ok(has(w, "warn", "fitted together with ng_reference"),
   "using a prf fitted with the reference model elsewhere warns, naming that model")
ok(!has(vd_compat(ref, pd_prod, "HV", pax), "warn", "fitted together with"),
   "no such warning on the model it was fitted with")

cat("\n== 3. rule 3: cohorts are not interchangeable ==\n")
ok(has(vd_compat(zh, pd_inf, "typical", pax), "info", "treat the combination as exploratory") ||
   identical(pd_inf$cohort, zh$cohort),
   "a cohort mismatch is flagged (or the cohorts agree)")
pd_other <- pd_inf; pd_other$cohort <- "Singapore treated outpatients"
ok(has(vd_compat(zh, pd_other, "typical", pax), "info", "exploratory"),
   "mismatched cohorts produce the exploratory note")

cat("\n== 4. rule 4: patient groups belong to their model ==\n")
ok(!vd_compat_ok(vd_compat(zh, pd_inf, "Geri", pax)),
   "a reference-model group is refused with the Zhang model")
ok(has(vd_compat(zh, pd_inf, "Geri", pax), "error", "not a patient group"), "the refusal says so")
ok(!vd_compat_ok(vd_compat(ref, pd_prod, "typical", pax)),
   "and the Zhang group is refused with the reference model")

cat("\n== 5. rules 5 and 6: the warnings a reader must see ==\n")
ok(has(vd_compat(ref, drug_pd_set(rit), "HV", rit), "warn", "placeholder"),
   "placeholder PD values warn")
eff_prod <- list(id = "e", label = "e", anchor = "effect", target = "production",
                 epsilon = 0.52, MW = 499.5, evidence = "clinically_fitted")
ok(has(vd_compat(ref, eff_prod, "HV", pax), "warn", "will not change the outcome"),
   "an effect-anchored set warns that the PBPK profile is inert")
ok(has(vd_compat(zh, pd_inf, "typical", pax), "info", "not the fitted reference model"),
   "choosing a non-reference model is stated on the scenario")

cat("\n== 6. the anchor must exist for the class ==\n")
exp_inf <- list(id = "x", label = "x", anchor = "exposure", target = "infection",
                Emax = 0.9, IC50 = 50, hill = 2, prf = 1, MW = 499.5)
e <- vd_compat(zh, exp_inf, "typical", pax)
ok(!vd_compat_ok(e) && has(e, "error", "no exposure-anchored form"),
   "an exposure-anchored set is refused for a class that has no exposure form")

cat("\n== 7. model selection and stored run ids ==\n")
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs), sprintf("stored run ids: %d of %d reproduce", n_ok, length(vdirs)))

s0 <- readRDS(file.path(vdirs[1], "results.rds"))$spec
id0 <- vd_run_id_for(s0)
s_ref <- s0; s_ref$model <- "ng_reference"
ok(identical(vd_run_id_for(s_ref), id0), "naming the reference model explicitly does not change the id")
s_zh <- s0; s_zh$model <- "zhang_tcle_immune"
ok(!identical(vd_run_id_for(s_zh), id0), "a different model gets its own run id")
s_bogus <- s0; s_bogus$model <- "no_such_model"
ok(inherits(try(vd_run_id_for(s_bogus), silent = TRUE), "try-error"),
   "an unknown model id fails rather than silently hashing as the reference")
ok(identical(spec_vd_model(list()), VD_DEFAULT_MODEL),
   "a spec with no model field resolves to the reference (pre-Phase-C runs)")
ok(setequal(names(vd_model_choices()),
            vapply(vd_model_ids(), function(i) vd_load_model(i)$label, "")),
   "the selector lists every registered model by label")
ok(all(c(ref$label, zh$label) %in% names(vd_model_choices())),
   "including the reference and the Zhang entries by their own labels")
# the two DisCoVeRy entries were parked with remdesivir on 2026-12-05
# (parked/remdesivir/models/); checked again as soon as they are moved back
if (!all(c("discovery_vk", "discovery_vk_highvl") %in% vd_model_ids()))
  cat("  SKIP   both DisCoVeRy entries are parked (parked/remdesivir/models/)\n") else
  ok(all(c(vd_load_model("discovery_vk")$label,
           vd_load_model("discovery_vk_highvl")$label) %in% names(vd_model_choices())),
     "including both DisCoVeRy entries, which differ only in the population they were fitted to")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
