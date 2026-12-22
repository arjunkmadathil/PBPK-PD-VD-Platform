# Regression test for PD parameter sets (plan phase A1).
# Asserts that stored run ids still reproduce, that drug_pd() is unchanged for
# legacy drug entries, and that two PD sets can never share a run id.
#   Rscript scripts/regression_pd_sets.R            (from the app folder)
#   Rscript scripts/regression_pd_sets.R <app dir>
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }

cat("\n== 1. drug_pd() matches the pre-pd_sets computation ==\n")
legacy_pd <- function(d) {
  num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  list(Emax = num(d$pd$Emax), IC50 = num(d$pd$IC50_nM), hill = num(d$pd$hill), prf = num(d$pd$prf),
       MW = num(d$antiviral$mw_g_per_mol), target = if (is.null(d$pd$target)) "production" else d$pd$target)
}
for (id in names(DRUGS)) {
  d <- DRUGS[[id]]
  ok(identical(drug_pd(d), legacy_pd(d)), sprintf("%s: drug_pd() identical to legacy", id))
  ok(identical(digest::digest(drug_pd(d), algo = "sha1"), digest::digest(legacy_pd(d), algo = "sha1")),
     sprintf("%s: sha1 of drug_pd() unchanged", id))
}

cat("\n== 2. stored PBPK run ids still reproduce ==\n")
dirs <- list.dirs(runs_root(), recursive = FALSE)
dirs <- dirs[file.exists(file.path(dirs, "results.rds"))]
n_ok <- sum(vapply(dirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  if (is.null(s$drug)) s$drug <- "paxlovid"
  identical(run_id_for(s), basename(x))
}, logical(1)))
ok(n_ok == length(dirs), sprintf("PBPK runs reproducing their id: %d of %d", n_ok, length(dirs)))

cat("\n== 3. stored outcome (PBPK-PD-VD) run ids still reproduce ==\n")
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs), sprintf("outcome runs reproducing their id: %d of %d", n_ok, length(vdirs)))

cat("\n== 4. pd_sets machinery ==\n")
pax <- drug_get("paxlovid")
ok(length(drug_pd_sets(pax)) == 1L, "paxlovid has one explicit set")
ok(drug_pd_default_id(pax) == "default", "paxlovid default set id is 'default'")
ok(drug_pd_set(pax)$evidence == "clinically_fitted", "paxlovid evidence = clinically_fitted")
ok(drug_pd_set(pax)$anchor == "exposure", "paxlovid anchor = exposure")
ok(drug_pd_ready(pax), "paxlovid PD ready")

rit <- drug_get("ritonavir")   # legacy entry, no pd_sets block
ok(length(drug_pd_sets(rit)) == 1L, "ritonavir (legacy) synthesises one set")
ok(drug_pd_set(rit)$evidence == "placeholder", "ritonavir evidence = placeholder (from pd_placeholder)")
ok(drug_pd_ready(rit), "ritonavir PD ready")

cat("\n== 5. multi-set and effect anchor (synthetic, not written to the library) ==\n")
fake <- pax
fake$pd_sets <- list(
  pax$pd_sets[[1]],
  list(id = "effect_demo", label = "Demo effect-anchored", anchor = "effect", target = "production",
       epsilon = 0.52, epsilon_ci = c(0.35, 0.69), epsilon_iiv_sd = 0.77,
       evidence = "clinically_fitted", cohort = "hospitalised"),
  list(id = "broken", label = "Missing epsilon", anchor = "effect", target = "production")
)
ok(length(drug_pd_sets(fake)) == 3L, "three sets parsed")
ok(drug_pd_sets(fake)[[1]]$id == "default", "default set sorts first")
e <- drug_pd_set(fake, "effect_demo")
ok(e$anchor == "effect" && e$epsilon == 0.52, "effect set: anchor and epsilon read")
ok(identical(e$epsilon_ci, c(0.35, 0.69)), "effect set: CI read")
ok(e$epsilon_iiv_scale == "logit", "effect set: IIV scale defaults to logit")
ok(is.finite(e$MW), "effect set: MW carried from the drug")
ok(drug_pd_ready(fake, "effect_demo"), "effect set with epsilon is ready")
ok(!drug_pd_ready(fake, "broken"), "effect set without epsilon is not ready")
ok(identical(unname(drug_pd_missing(fake, "broken")), "fitted effect (epsilon)"),
   "effect set reports the right missing value (not IC50)")
ok(identical(drug_pd(fake), drug_pd(pax)), "default set still returns the legacy shape")
ok(drug_pd_set(fake, "nope")$id == "default", "unknown set id falls back to default")

cat("\n== 6. run ids separate PD sets (the A3 cache collision) ==\n")
stored <- vdirs[1]
spec0 <- readRDS(file.path(stored, "results.rds"))$spec
dr <- spec_drug(jsonlite::read_json(file.path(spec0$pbpk_run_dir, "spec.json")))
cat(sprintf("  using stored run %s (drug: %s)\n", basename(stored), dr))
id0 <- vd_run_id_for(spec0)
ok(identical(id0, basename(stored)), "stored spec (no pd_set field) reproduces its id")

s_exp <- spec0; s_exp$pd_set <- drug_pd_default_id(drug_get(dr))
ok(identical(vd_run_id_for(s_exp), id0), "naming the default set explicitly does NOT change the id")

s_bad <- spec0; s_bad$pd_set <- "does_not_exist"
ok(identical(vd_run_id_for(s_bad), id0), "an unknown set id falls back to the default id")

# give that drug two extra sets and check each gets its own id
orig <- DRUGS[[dr]]
d2 <- orig
base_set <- drug_pd_sets(orig)[[1]]
mk <- function(id, prf) list(id = id, label = id, anchor = "exposure", target = "production",
                             Emax = base_set$Emax, IC50_nM = base_set$IC50,
                             hill = base_set$hill, prf = prf)
d2$pd_sets <- list(c(mk("default", base_set$prf), list(default = TRUE)), mk("altA", 40), mk("altB", 60))
DRUGS[[dr]] <- d2; assign("DRUGS", DRUGS, envir = globalenv())

ok(identical(vd_run_id_for(spec0), id0), "adding sets does not disturb the default id")
sA <- spec0; sA$pd_set <- "altA"
sB <- spec0; sB$pd_set <- "altB"
idA <- vd_run_id_for(sA); idB <- vd_run_id_for(sB)
ok(!identical(idA, id0), "altA gets an id of its own (was the collision)")
ok(!identical(idB, id0), "altB gets an id of its own")
ok(!identical(idA, idB), "altA and altB differ from each other")
ok(drug_pd(drug_get(dr), "altA")$prf == 40 && drug_pd(drug_get(dr), "altB")$prf == 60,
   "each set returns its own prf")

# values, not just the name, must be in the key: same id, edited values -> new hash
d3 <- d2; d3$pd_sets[[2]]$prf <- 41
DRUGS[[dr]] <- d3; assign("DRUGS", DRUGS, envir = globalenv())
ok(!identical(vd_run_id_for(sA), idA), "editing a set's values changes its id (no stale cache)")

DRUGS[[dr]] <- orig; assign("DRUGS", DRUGS, envir = globalenv())
ok(identical(vd_run_id_for(spec0), id0), "restoring the library restores the original id")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
