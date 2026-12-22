# Regression test for the PK-Sim worker (Phase G, Stage 2).
#
# Stage 1 proved that adding an engine changed nothing. This script is about the
# engine actually being right, and it pins the two things most likely to be
# quietly wrong:
#
#   1. THE PATCHES. The .pkml files are deliberately not patched. Every patch is
#      declared in the drug entry, applied by the worker, and reported in
#      `applied` with its before and after value. A patch whose path stops
#      matching must FAIL the run, not be skipped.
#   2. THE UNITS. PK-Sim reports minutes and micromolar; this platform is hours
#      and mg/L. A unit slip produces a profile that plots perfectly and is wrong
#      by a factor of the molecular weight, so the conversion is checked against
#      an independently computed value rather than trusted.
#
#   Rscript scripts/regression_pksim_adapter.R [app dir] [nosim]
#
# `nosim` skips the one section that actually simulates (~25 s); everything else
# only loads the model, which is enough to exercise the patch logic.
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
nosim <- "nosim" %in% commandArgs(TRUE)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/engines.R", "R/vd_spec.R", "R/vd_engine.R",
            "R/jobs.R", "R/analysis.R", "R/pksim_worker.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", msg, "\n"); if (!isTRUE(cond)) fail <<- fail + 1L }
skip <- function(msg) cat("  SKIP  ", msg, "\n")

pax <- drug_get("paxlovid")
files <- drug_pbpk_model_names(pax, "pksim")
decl <- if (length(files)) drug_pbpk_model(pax, files[1], "pksim") else NULL

cat("\n== 1. the drug entry declares the model, not the code ==\n")
ok(length(files) >= 1L, sprintf("Paxlovid declares %d PK-Sim model(s)", length(files)))
ok(!is.null(decl), "and the declaration is found by file name")
ok(file.exists(files[1]), sprintf("the declared file exists (%s)", basename(files[1])))
ok(is.null(drug_pbpk_model(pax, "not-a-model.pkml", "pksim")),
   "an undeclared file resolves to NULL, so the worker refuses it rather than guessing its patches")
ok(identical(drug_pbpk_model_names(pax, PBPK_DEFAULT_ENGINE), as.character(unlist(pax$workspaces))),
   "and the Simcyp list is still exactly the drug's `workspaces`, unchanged by any of this")

cat("\n== 2. the declaration is complete and well formed ==\n")
ok(all(c("file", "label", "compounds", "patches") %in% names(decl)),
   "the model declares file, label, compounds and patches")
ok(!is.null(decl$population), "and states its population (or says it has none)")
cs <- drug_pbpk_model_series(decl)
ok(length(cs) >= 1L && all(cs %in% c("sub_inh", "sub_noinh", "inh")),
   sprintf("every compound maps to a contract series (%s)", paste(cs, collapse = ", ")))
ops <- vapply(decl$patches, function(p) as.character(p$op), "")
ok(all(ops %in% c("set", "scale", "scale_by_ref")),
   sprintf("every patch uses a known op (%s)", paste(unique(ops), collapse = ", ")))
ok(all(vapply(decl$patches, function(p) nzchar(as.character(p$path)), TRUE)),
   "every patch names a parameter path")
ok(all(vapply(decl$patches, function(p) !is.null(p$why) && nzchar(as.character(p$why)), TRUE)),
   "and says why it exists: a patch with no stated reason is not reviewable")
ok(all(vapply(decl$patches, function(p) switch(as.character(p$op),
       set = !is.null(p$value),
       scale = !is.null(p$factor),
       scale_by_ref = !is.null(p$factor) && !is.null(p$ref_path), FALSE), TRUE)),
   "and carries the fields its op needs")
ok(length(decl$patches) == 5L,
   sprintf("all five README patches are declared: the P-gp kcat rescale and four permeabilities (%d)",
           length(decl$patches)))

cat("\n== 3. this run cannot drive the PD-VD layer, and the app knows it ==\n")
# There is no nirmatrelvir PK-Sim model, so the only PK-Sim run available here is
# the booster. The PD layer reads "sub_inh"; this must be refused up front rather
# than producing an outcome simulation from a booster profile.
ok(!"sub_inh" %in% cs, "the declared model carries no antiviral series")
sp_pk <- list(drug = "paxlovid", engine = "pksim", workspace = files[1])
ok(!spec_drives_pd(sp_pk), "so spec_drives_pd() says no for this PK-Sim spec")
ok(spec_drives_pd(list(drug = "paxlovid", workspace = unlist(pax$workspaces)[1])),
   "while a Simcyp spec still says yes (no stored run loses its place in the picker)")
ok(spec_drives_pd(list()), "and a spec with no engine field at all says yes")

cat("\n== 4. the patch applier, against the real model ==\n")
if (!isTRUE(pbpk_engine_available("pksim", app_dir())$ok)) {
  skip("PK-Sim is not available here; the patch and unit checks need ospsuite")
} else local({
  suppressWarnings(suppressMessages(library(ospsuite)))
  sim <- loadSimulation(normalizePath(files[1]), loadFromCache = FALSE)

  ap <- pksim_apply_patches(sim, decl$patches)
  ok(all(c("setting", "set_ok", "engine_value", "patch_from", "patch_to") %in% names(ap)),
     "the applied rows carry setting, set_ok, engine_value and the before/after values")
  ok(nrow(ap) == length(decl$patches),
     sprintf("every declared patch produced a row (%d of %d)", nrow(ap), length(decl$patches)))
  ok(all(ap$set_ok), "every patch applied and read back to the value it asked for")

  # Why the patches are no-ops on THIS model, stated as an assertion rather than a
  # comment: the standalone ritonavir model already carries the merged model's
  # reference concentration, so the kcat rescale cancels exactly.
  ref <- getAllParametersMatching("**|P-gp|Reference concentration", sim)
  ok(length(ref) == 1L && isTRUE(all.equal(ref[[1]]$value, 1.41, tolerance = 1e-6)),
     "the P-gp reference concentration in this model is 1.41 umol/L")
  ok(all(ap$patch_from == ap$patch_to),
     "so all five patches are no-ops here, and `applied` shows them as unchanged rather than hiding them")

  # The ops themselves have to work, or a model that DOES need patching would be
  # silently under-patched. Checked on a throwaway copy of the parameter.
  s2 <- loadSimulation(normalizePath(files[1]), loadFromCache = FALSE)
  kc <- function(s) getAllParametersMatching("**|Ritonavir|P-gp-fitted|kcat", s)[[1]]$value
  base <- kc(s2)
  a_scale <- pksim_apply_patches(s2, list(list(path = "**|Ritonavir|P-gp-fitted|kcat",
                                               op = "scale", factor = 2)))
  ok(isTRUE(all.equal(kc(s2), base * 2, tolerance = 1e-9)) && isTRUE(a_scale$set_ok),
     sprintf("op 'scale' multiplies the value the engine holds (%.3g -> %.3g)", base, kc(s2)))
  a_set <- pksim_apply_patches(s2, list(list(path = "**|Ritonavir|P-gp-fitted|kcat",
                                             op = "set", value = 0.5)))
  ok(isTRUE(all.equal(kc(s2), 0.5, tolerance = 1e-9)) && isTRUE(a_set$set_ok),
     "op 'set' writes an absolute value")

  # The failure that matters: a path that no longer matches must be reported as a
  # failure, because start_job()'s worker turns any set_ok == FALSE into a refusal.
  bad <- pksim_apply_patches(sim, list(list(path = "**|NoSuchParameter|kcat", op = "scale", factor = 2)))
  ok(nrow(bad) == 1L && !bad$set_ok[1] && grepl("no parameter matched", bad$engine_value[1]),
     "a patch path that matches nothing is reported as a FAILED setting, not skipped")
  bad2 <- pksim_apply_patches(sim, list(list(path = "**|Ritonavir|P-gp-fitted|kcat",
                                             op = "scale_by_ref", factor = 1,
                                             ref_path = "**|NoSuchReference")))
  ok(nrow(bad2) == 1L && !bad2$set_ok[1], "and so is a scale_by_ref whose reference is missing")
  ok(inherits(try(pksim_apply_patches(sim, list(list(path = "**|Ritonavir|P-gp-fitted|kcat",
                                                     op = "nonsense"))), silent = TRUE), "try-error"),
     "an unknown op fails loudly instead of being ignored")
  ok(nrow(pksim_apply_patches(sim, NULL)) == 0L, "and a model with no declared patches is fine")
})

cat("\n== 5. the protocol is read from the model, not assumed ==\n")
if (!isTRUE(pbpk_engine_available("pksim", app_dir())$ok)) {
  skip("needs ospsuite")
} else local({
  suppressWarnings(suppressMessages(library(ospsuite)))
  sim <- loadSimulation(normalizePath(files[1]), loadFromCache = FALSE)
  d <- pksim_read_dosing(sim)
  ok(isTRUE(all.equal(d$dose_mg, 100, tolerance = 1e-6)),
     sprintf("dose read back as %g mg (the .pkml stores kg)", d$dose_mg))
  ok(d$n_doses == 10L, sprintf("%d applications found", d$n_doses))
  ok(isTRUE(all.equal(d$tau_h, 12, tolerance = 1e-9)),
     sprintf("interval read back as %g h (the .pkml stores minutes)", d$tau_h))
  ok(isTRUE(all.equal(d$end_h, 168, tolerance = 1e-9)),
     sprintf("simulated to %g h", d$end_h))
  ok(isTRUE(d$doses_uniform), "and every application is the same size, so one dose describes the protocol")
  ok(d$n_doses * d$tau_h == 120, "10 doses x 12 h is the 5-day Paxlovid ritonavir course")
})

cat("\n== 6. a real run: the contract, the units, and the PK table ==\n")
if (nosim) {
  skip("nosim: the simulation was not run")
} else if (!isTRUE(pbpk_engine_available("pksim", app_dir())$ok)) {
  skip("needs ospsuite")
} else local({
  run_dir <- file.path(tempdir(), "regr_pksim")
  unlink(run_dir, recursive = TRUE)
  job <- list(type = "simulate", wksz = normalizePath(files[1]), run_dir = run_dir,
              cfg = APP_CONFIG, spec = sp_pk, engine = "pksim", model = decl)
  res_ok <- pksim_worker(job)
  ok(isTRUE(res_ok), "the worker reported success")
  st <- if (file.exists(file.path(run_dir, "status.log"))) readLines(file.path(run_dir, "status.log")) else character()
  ok(length(st) && grepl(" DONE\\s*$", st[length(st)]),
     "status.log ends in DONE, which is the only thing job_state() reads")
  ok(!file.exists(file.path(run_dir, "error.txt")), "and no error.txt was written")
  ok(file.exists(file.path(run_dir, "results.rds")), "results.rds exists")

  r <- readRDS(file.path(run_dir, "results.rds"))
  ok(all(c("profiles", "pk", "demo", "spec", "applied", "meta") %in% names(r)),
     "the result carries profiles, pk, demo, spec, applied and meta (the contract)")
  ok(all(c("id", "series", "time", "conc") %in% names(r$profiles)),
     "profiles has id, series, time and conc")
  ok(all(r$profiles$series %in% c("sub_inh", "sub_noinh", "inh")),
     "and only contract series names")
  ok(setequal(unique(r$profiles$series), cs),
     sprintf("the series produced are exactly the ones declared (%s)",
             paste(unique(r$profiles$series), collapse = ", ")))
  ok(all(c("setting", "set_ok", "engine_value") %in% names(r$applied)),
     "applied has the contract's three columns")
  ok(all(r$applied$set_ok), "and every setting, patches included, applied cleanly")
  ok(all(c("sim_secs", "n_sub", "finished") %in% names(r$meta)),
     "meta records sim_secs, n_sub and finished")
  ok(is.null(r$meta$engine),
     "meta$engine is left unset: in a Simcyp result it is the Simcyp VERSION, and reusing it here would read as one")
  ok(identical(r$meta$conc_unit, APP_CONFIG$conc_unit),
     sprintf("meta states the concentration unit (%s)", r$meta$conc_unit))

  # ---- the units, checked against an independent conversion -----------------
  ok(isTRUE(all.equal(max(r$profiles$time), 168, tolerance = 1e-6)),
     sprintf("time is HOURS, not the engine's minutes (max %.4g, not %.0f)",
             max(r$profiles$time), 168 * 60))
  ok(min(diff(sort(unique(r$profiles$time)))) > 0.01,
     "and the grid is in hours throughout, not a mix")
  cmax <- max(r$profiles$conc)
  # ritonavir MW 720.94 g/mol; 1.733 umol/L is what the engine reports for this model
  expect <- 1.733 * 720.94 / 1000
  ok(abs(cmax - expect) / expect < 0.02,
     sprintf("concentration is mg/L: Cmax %.4g mg/L, within 2%% of umol/L x MW/1000 = %.4g", cmax, expect))
  ok(cmax > 0.1 && cmax < 10,
     "and the magnitude is right for ritonavir 100 mg BID, which a molar/mass slip would not be")

  # ---- the PK table has to look like the Simcyp one -------------------------
  sim_runs <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
  sim_runs <- sim_runs[file.exists(file.path(sim_runs, "results.rds"))]
  if (!length(sim_runs)) skip("no stored Simcyp run to compare the pk layout against") else {
    ref_pk <- readRDS(file.path(sim_runs[1], "results.rds"))$pk
    ok(setequal(names(r$pk), names(ref_pk)),
       sprintf("the pk table has the same %d columns as a Simcyp run's, so analysis.R reads both",
               ncol(ref_pk)))
  }
  ok(all(c(-1L, 1L, 10L) %in% r$pk$Dose),
     "pk covers the whole profile (Dose -1) and every dosing interval")
  ok(all(is.na(r$pk$HalfLife)) && all(is.na(r$pk$LambdaZ)),
     "the terminal-phase columns are NA, not invented: nothing here fits a lambda-z")
  ss <- r$pk[r$pk$Dose == 9L, ]
  d1 <- r$pk[r$pk$Dose == 1L, ]
  ok(nrow(ss) && nrow(d1) && ss$Cmax > d1$Cmax,
     sprintf("and it accumulates to steady state as it should (dose 1 Cmax %.3g -> dose 9 %.3g mg/L)",
             d1$Cmax, ss$Cmax))

  # ---- the app's own readers survive this run ------------------------------
  ok(identical(pk_dose_series(r), "inh"),
     "pk_dose_series() falls back to the series this run actually has")
  dt <- dose_table(r)
  ok(is.data.frame(dt) && nrow(dt) == 10L,
     sprintf("dose_table() still returns the dose grid (%d rows) instead of nothing", nrow(dt)))
  pind <- pk_individual(r, NA_real_, 12, labels = c(sub_inh = "a", sub_noinh = "b", inh = "Ritonavir"))
  ok(is.data.frame(pind) && any(is.finite(pind$Ctrough)),
     "pk_individual() computes troughs from the profile for this run")
})

cat("\n== 7. virtual populations ==\n")
# A .pkml holds one individual. A `pop` block in the spec makes the worker build
# a PK-Sim virtual population instead. Three things have to hold or the feature
# is worse than not having it:
#   * a run with no `pop` block hashes exactly as it did before, so the stored
#     single-individual run still loads;
#   * the request is validated here, not half-applied as PK-Sim defaults;
#   * a population parameter that a declared patch also sets is REFUSED, because
#     the population is applied after the patches and would silently undo one.
sp_pop <- c(sp_pk, list(pop = list(population = "Asian_Tanaka_1996", n = 4L,
                                   age_min = 20, age_max = 64, prop_female = 0.5, seed = 1L)))
ok(!identical(run_id_for(sp_pk), run_id_for(sp_pop)),
   "a population run and the same model without one are different results with different ids")
stored_pk <- file.path(runs_root(), "dadb51964c43", "spec.json")
if (!file.exists(stored_pk)) skip("the single-individual PK-Sim run is not stored here") else
  ok(identical(run_id_for(jsonlite::read_json(stored_pk)), "dadb51964c43"),
     "and the stored single-individual PK-Sim run still hashes to the id it is stored under")
# The trap this guards against, pinned as a fact about R rather than a comment:
# `$pop` partial-matches `population_file`, so reading the population block with
# `$` rewrote the hash key of every stored Simcyp spec the first time this was
# written. Every `pop` access in the app uses [["pop"]] for this reason.
probe <- list(population_file = "Sim-Chinese.lbrz")
ok(is.null(probe[["pop"]]) && !is.null(probe$pop),
   "`$pop` partial-matches a spec's population_file and [[\"pop\"]] does not")
# And the consequence, on the real stored runs: every Simcyp spec that names a
# population file still hashes to the id it is stored under.
orphans <- c("281b5d3eeff0", "52d0d5f223f5", "b54a3e8f93db", "e3fcf24e04d9", "f9703cc439f4")
pf_dirs <- Filter(function(d) {
  f <- file.path(d, "spec.json")
  file.exists(f) && nzchar(as.character(jsonlite::read_json(f)$population_file %||% "")) &&
    !basename(d) %in% orphans
}, list.dirs(runs_root(), recursive = FALSE))
ok(length(pf_dirs) > 0L && all(vapply(pf_dirs, function(d)
     identical(run_id_for(jsonlite::read_json(file.path(d, "spec.json"))), basename(d)), TRUE)),
   sprintf("and all %d stored Simcyp runs that name a population file still hash to their own id",
           length(pf_dirs)))
ok(!identical(run_id_for(sp_pop), run_id_for(modifyList(sp_pop, list(pop = modifyList(sp_pop$pop, list(seed = 2L)))))),
   "the seed is part of the id, so a stored population run reproduces rather than being redrawn")
ok(!identical(run_id_for(sp_pop), run_id_for(modifyList(sp_pop, list(pop = modifyList(sp_pop$pop, list(n = 5L)))))),
   "and so is the subject count")

pops <- pbpk_engine_populations("pksim")
ok(length(pops) >= 3L, sprintf("the engine registry lists %d populations, as data", length(pops)))
ok(!pbpk_engine_builds_populations(PBPK_DEFAULT_ENGINE),
   "the reference engine builds none: its population is a file, chosen in a different control")
ok(!any(c("Pregnant", "Preterm") %in% pops),
   "and the two gestational-age populations are left out, since this page supplies an adult age range")

ok(is.null(pksim_pop_request(sp_pk)), "a spec with no pop block asks for no population")
req <- pksim_pop_request(sp_pop)
ok(is.list(req) && req$n == 4L && identical(req$population, "Asian_Tanaka_1996"),
   "and a complete one is read back as it was written")
bad_req <- function(mod) {
  s <- sp_pop; s$pop <- modifyList(s$pop, mod)
  inherits(try(pksim_pop_request(s), silent = TRUE), "try-error")
}
ok(bad_req(list(n = 0L)), "a population of zero subjects is refused")
ok(bad_req(list(age_min = 70)), "an age range that runs backwards is refused")
ok(bad_req(list(prop_female = 50)), "and a proportion female of 50 is refused: this platform states it as 0-1")
ok(bad_req(list(population = "")), "an unnamed population is refused")

if (!isTRUE(pbpk_engine_available("pksim", app_dir())$ok)) {
  skip("needs ospsuite for the population checks against the package itself")
} else local({
  suppressWarnings(suppressMessages(library(ospsuite)))
  known <- unlist(ospsuite::HumanPopulation, use.names = FALSE)
  ok(all(pops %in% known),
     "every population the registry offers exists in this ospsuite build, so the list cannot have drifted")
  # The clash refusal, exercised without building anything: a fake population
  # whose parameter paths include one the patches set.
  fake <- list(allParameterPaths = c("Organism|Weight",
                                     "Neighborhoods|Fat_int_Fat_cell|Ritonavir|P (interstitial->intracellular)"))
  ap <- data.frame(setting = paste0("patch: ", fake$allParameterPaths[2]), set_ok = TRUE,
                   engine_value = "1e-05", patch_from = "1e-05", patch_to = "1e-05")
  ok(inherits(try(pksim_refuse_population_patch_clash(fake, ap), silent = TRUE), "try-error"),
     "a population that sets a patched parameter is refused, not warned about")
  ok(isTRUE(pksim_refuse_population_patch_clash(list(allParameterPaths = "Organism|Weight"), ap)),
     "while a population that touches nothing the patches touch is fine")
  ok(isTRUE(pksim_refuse_population_patch_clash(fake, pksim_applied_empty())),
     "and a model with no patches cannot clash")
})

if (nosim) {
  skip("nosim: no population was built or simulated")
} else if (!isTRUE(pbpk_engine_available("pksim", app_dir())$ok)) {
  skip("needs ospsuite")
} else local({
  run_dir <- file.path(tempdir(), "regr_pksim_pop")
  unlink(run_dir, recursive = TRUE)
  job <- list(type = "simulate", wksz = normalizePath(files[1]), run_dir = run_dir,
              cfg = APP_CONFIG, spec = sp_pop, engine = "pksim", model = decl)
  ok(isTRUE(pksim_worker(job)), "the worker ran a 4-subject Asian_Tanaka_1996 population")
  f <- file.path(run_dir, "results.rds")
  if (!file.exists(f)) {
    e <- file.path(run_dir, "error.txt")
    ok(FALSE, paste("no results.rds:", if (file.exists(e)) paste(readLines(e), collapse = " ") else "?"))
  } else {
    r <- readRDS(f)
    ok(identical(as.integer(r$meta$n_sub), 4L),
       sprintf("meta reports the subject count the population actually held (%d)", r$meta$n_sub))
    ok(length(unique(r$profiles$id)) == 4L,
       "the profiles carry one trace per subject, not one median")
    ok(length(unique(r$pk$Individual)) == 4L, "and the pk table is per subject too")
    ok(nrow(r$demo) == 4L, "demo has a row per subject, rather than the placeholder single row")
    # The contract names these; the app shows a column only when it is complete.
    ok(all(c("id", "Age", "Sex", "BW", "HT") %in% names(r$demo)),
       sprintf("demo reports %s", paste(setdiff(names(r$demo), "id"), collapse = ", ")))
    ok(all(r$demo$Sex %in% c("M", "F")),
       "sex is M/F, as in every stored Simcyp run, not PK-Sim's MALE/FEMALE")
    # The unit trap: populationToDataFrame() returns PK-Sim BASE units, in which
    # height is DECIMETRES. A hand conversion is how a population ends up 10x short.
    ok(all(r$demo$HT > 120 & r$demo$HT < 210),
       sprintf("height is centimetres (%.0f-%.0f), not the engine's decimetres",
               min(r$demo$HT), max(r$demo$HT)))
    ok(all(r$demo$BW > 30 & r$demo$BW < 150),
       sprintf("weight is kilograms (%.0f-%.0f)", min(r$demo$BW), max(r$demo$BW)))
    ok(all(r$demo$Age >= 20 & r$demo$Age <= 64),
       sprintf("every age is inside the range that was asked for (%.0f-%.0f y)",
               min(r$demo$Age), max(r$demo$Age)))
    ok(!"GFR" %in% names(r$demo) || all(r$demo$GFR > 20 & r$demo$GFR < 300),
       "GFR, if reported, is mL/min and physiological -- it is derived from PK-Sim's own identity and omitted if that identity does not hold")
    ok(!"SerumCreatinine" %in% names(r$demo),
       "and serum creatinine is absent rather than invented: a PK-Sim population does not carry it")

    pr <- r$applied[grepl("^population", r$applied$setting), ]
    ok(nrow(pr) >= 4L, sprintf("`applied` reports the population in %d rows", nrow(pr)))
    val <- function(k) pr$engine_value[pr$setting == k][1]
    ok(identical(val("population"), "Asian_Tanaka_1996"), "including which population was built")
    ok(identical(val("population_subjects"), "4"), "the subject count read back off it")
    ok(identical(val("population_seed"), "1"), "and the seed PK-Sim reports, not the one we asked for")
    ok(grepl("drawn", val("population_age_y")) && grepl("requested", val("population_age_y")),
       "the age range states both what was drawn and what was requested, which with few subjects differ")
    ok(grepl("^[0-9]+ of 4 drawn", val("population_female")),
       sprintf("and so does the sex split (%s)", val("population_female")))
    ok(grepl("Asian_Tanaka_1996", r$meta$population) && grepl("seed", r$meta$population),
       "meta$population describes the population in words, which is what the comparison view prints")

    # Same seed, same population: a stored run that could not be reproduced would
    # make its run id a lie.
    run2 <- file.path(tempdir(), "regr_pksim_pop2")
    unlink(run2, recursive = TRUE)
    job2 <- job; job2$run_dir <- run2
    pksim_worker(job2)
    r2 <- readRDS(file.path(run2, "results.rds"))
    ok(isTRUE(all.equal(r$demo[, setdiff(names(r$demo), "Sex")],
                        r2$demo[, setdiff(names(r2$demo), "Sex")], tolerance = 1e-9)),
       "the same seed draws the same individuals, so the run id means what it says")
    ok(isTRUE(all.equal(r$profiles$conc, r2$profiles$conc, tolerance = 1e-9)),
       "and the same profiles")
  }
})

cat("\n== 9. patient groups, and the chain on either engine ==\n")
# (section 10, "no stored run moved", stays last: it is the standing guarantee)
# The PBPK page offers one "Patient population" list; which entries it holds is the
# engine's business. A group is the scientific thing (healthy adults, geriatric,
# renal impairment); each engine declares its own realisation of it, or none.
{
  g_sim <- pbpk_groups_for_engine(PBPK_DEFAULT_ENGINE)
  g_pk  <- pbpk_groups_for_engine("pksim")
  ok(length(g_sim) >= 4L, sprintf("Simcyp realises %d of the registry's groups", length(g_sim)))
  ok(length(g_pk) >= 1L && all(g_pk %in% g_sim),
     "PK-Sim realises a subset of them, never a group Simcyp cannot run")
  ok(all(vapply(g_sim, function(k) identical(pbpk_group_for_engine(k, PBPK_DEFAULT_ENGINE)$status,
                                             "validated"), TRUE)),
     "every Simcyp group is the paper's own population, so all are marked validated")
  ok(all(vapply(g_pk, function(k) {
        e <- pbpk_group_for_engine(k, "pksim")
        identical(e$status, "validated") || (identical(e$status, "stand_in") && nzchar(e$note %||% ""))
      }, TRUE)),
     "and a PK-Sim group is either validated or a stand-in that says why")
  # The invariant that survives a status being upgraded. "validated" is the team's
  # judgement that a realisation may be used for a group; it is NOT a claim that the
  # realisation is the population the paper used. Whenever those two differ -- as
  # they do for PK-Sim's Asian_Tanaka_1996, accepted for HV and Geri on 2026-12-06 --
  # the realisation must carry a note, because the status no longer flags it.
  diff_pop <- unlist(lapply(names(PBPK_PRESETS), function(k)
    lapply(names(PBPK_PRESETS[[k]]$engines), function(e) {
      g <- pbpk_group_for_engine(k, e)
      if (is.null(g) || identical(as.character(g$population),
                                  as.character(PBPK_PRESETS[[k]]$population))) NULL
      else list(k = k, e = e, note = g$note %||% "")
    })), recursive = FALSE)
  diff_pop <- Filter(Negate(is.null), diff_pop)
  ok(length(diff_pop) > 0L && all(vapply(diff_pop, function(x) nzchar(x$note), TRUE)),
     sprintf("each of the %d realisation(s) that is not the paper's own population says so in a note",
             length(diff_pop)))
  # A group an engine does not realise must be absent from the list, not inert in it.
  unreal <- setdiff(g_sim, g_pk)
  ok(length(unreal) > 0L && all(vapply(unreal, function(k)
        is.null(pbpk_group_for_engine(k, "pksim")), TRUE)),
     sprintf("the %d group(s) PK-Sim cannot realise resolve to NULL, so the page cannot offer them",
             length(unreal)))
  # The label the user reads has to carry the status: a stand-in says so, a
  # validated realisation does not whisper it.
  lbl_ok <- function(eng) {
    ch <- pbpk_group_choices(eng)
    if (!length(ch)) return(TRUE)
    all(vapply(seq_along(ch), function(i)
      identical(pbpk_group_for_engine(ch[[i]], eng)$status, "stand_in") ==
        grepl("stand-in", names(ch)[i], fixed = TRUE), TRUE))
  }
  ok(lbl_ok("pksim") && lbl_ok(PBPK_DEFAULT_ENGINE),
     "a stand-in is marked as one in the list the user reads, and only a stand-in is")

  # Every stored run resolves to a group or to NA; a group may never be invented.
  pd <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
  pd <- pd[file.exists(file.path(pd, "spec.json"))]
  gs <- vapply(pd, function(x) pbpk_group_of_spec(jsonlite::read_json(file.path(x, "spec.json"))),
               character(1))
  ok(all(is.na(gs) | gs %in% names(PBPK_PRESETS)),
     sprintf("all %d stored runs resolve to a registry group or to NA", length(gs)))

  # The point of the group: the outcome picker stops caring which engine ran the PK.
  hv <- pbpk_history_for("Sim-Chinese Healthy Volunteers")
  ok(!is.null(hv) && any(hv$engine != pbpk_engine_label(PBPK_DEFAULT_ENGINE)),
     "the HV outcome picker offers a non-Simcyp profile, so the chain is not engine-bound")
  ok(!is.null(hv) && all(vapply(hv$run_id, function(id) {
        s <- jsonlite::read_json(file.path(app_dir(), APP_CONFIG$runs_dir, id, "spec.json"))
        identical(pbpk_group_of_spec(s), "HV") ||
          identical(as.character(s$population_file %||% ""), "Sim-Chinese Healthy Volunteers.lbrz")
      }, TRUE)),
     "and every profile it offers is that group, by name or by realisation")
}

# The unlock: the same .pkml is declared twice, as the booster under Paxlovid and as
# the antiviral under ritonavir. Only the second can drive PD, and the two
# declarations must patch the model identically or they are not the same model.
{
  pax <- drug_get("paxlovid"); rit <- drug_get("ritonavir")
  f_rit <- drug_pbpk_model_names(rit, "pksim")
  ok(length(f_rit) == 1L, "ritonavir declares one PK-Sim model")
  d_rit <- drug_pbpk_model(rit, f_rit[1], "pksim")
  d_pax <- drug_pbpk_model(pax, f_rit[1], "pksim")
  ok(!is.null(d_pax), "and it is the very file the Paxlovid entry declares")
  ok(identical(drug_pbpk_model_series(d_rit), "sub_inh"),
     "under ritonavir the compound takes the antiviral role")
  ok(identical(drug_pbpk_model_series(d_pax), "inh"),
     "under Paxlovid the same compound takes the booster role")
  norm <- function(p) lapply(p[order(vapply(p, function(x) as.character(x$path), ""))],
                             function(x) x[intersect(c("path", "op", "value", "factor", "ref_path"),
                                                     names(x))])
  ok(isTRUE(all.equal(norm(d_rit$patches), norm(d_pax$patches))),
     "and both declarations patch the model identically, as the drug.json note promises")
  ok(spec_drives_pd(list(drug = "ritonavir", engine = "pksim", workspace = f_rit[1])),
     "so a PK-Sim run under the ritonavir entry CAN drive the PD-VD layer")
  ok(!spec_drives_pd(list(drug = "paxlovid", engine = "pksim", workspace = f_rit[1])),
     "while the same file under the Paxlovid entry still cannot")
}

# The outcome page's four facts, resolved for a run of either engine.
{
  pd <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
  pd <- pd[file.exists(file.path(pd, "results.rds")) & file.exists(file.path(pd, "spec.json"))]
  fa <- lapply(basename(pd), pbpk_profile_facts)
  names(fa) <- basename(pd)
  ok(all(vapply(fa, function(f) is.list(f) &&
        all(c("dose_mg", "tau_h", "n_doses", "days", "population", "population_short",
              "group", "engine", "source") %in% names(f)), TRUE)),
     sprintf("pbpk_profile_facts() answers for all %d finished runs", length(fa)))
  sim_f <- fa[vapply(fa, function(f) identical(f$engine, PBPK_DEFAULT_ENGINE), TRUE)]
  ok(length(sim_f) > 0L && all(vapply(sim_f, function(f)
        identical(f$source, "the run's own settings") && is.finite(f$days), TRUE)),
     "a Simcyp run's regimen comes from its own spec, as it always has")
  pk_f <- fa[vapply(fa, function(f) !identical(f$engine, PBPK_DEFAULT_ENGINE), TRUE)]
  ok(length(pk_f) > 0L && all(vapply(pk_f, function(f)
        identical(f$source, "read back out of the model file"), TRUE)),
     "and another engine's is read back out of the model file")
  ok(all(vapply(pk_f, function(f) is.finite(f$days) && f$days > 0, TRUE)),
     "so a PK-Sim profile has a treatment length, which reading the spec gave it empty")
  ok(all(vapply(fa, function(f) !grepl(",", f$population_short, fixed = TRUE), TRUE)),
     "and the chip-sized population name is one clause, whatever the engine wrote")
  # Caching must not outlive a re-run of the same id.
  one <- names(fa)[1]
  ok(identical(pbpk_profile_facts(one), fa[[one]]), "the facts cache returns the same answer twice")
}

# The demonstration itself: one outcome run driven by Simcyp, one by PK-Sim.
{
  vd <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
  vd <- vd[file.exists(file.path(vd, "results.rds"))]
  eng <- vapply(vd, function(x) {
    s <- readRDS(file.path(x, "results.rds"))$spec
    if (is.null(s$pbpk_run_dir)) return(NA_character_)
    f <- pbpk_profile_facts(basename(as.character(s$pbpk_run_dir)))
    if (is.null(f)) NA_character_ else f$engine
  }, character(1))
  ok(any(eng == PBPK_DEFAULT_ENGINE, na.rm = TRUE) && any(eng == "pksim", na.rm = TRUE),
     "stored outcome runs exist for both engines: the PBPK-PD-VD chain runs on either")
}

cat("\n== 10. no stored run moved ==\n")
pdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
pdirs <- pdirs[file.exists(file.path(pdirs, "spec.json"))]
known_orphans <- c("281b5d3eeff0", "52d0d5f223f5", "b54a3e8f93db", "e3fcf24e04d9", "f9703cc439f4")
repro <- vapply(pdirs, function(x)
  isTRUE(try(identical(run_id_for(jsonlite::read_json(file.path(x, "spec.json"))), basename(x)),
             silent = TRUE)), logical(1))
ok(setequal(basename(pdirs[!repro]), intersect(known_orphans, basename(pdirs))),
   sprintf("stored PBPK run ids: %d of %d reproduce; the rest are the known label-era runs",
           sum(repro), length(pdirs)))
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x)
  isTRUE(try(identical(vd_run_id_for(readRDS(file.path(x, "results.rds"))$spec), basename(x)),
             silent = TRUE)), logical(1)))
ok(n_ok == length(vdirs),
   sprintf("stored outcome run ids: %d of %d reproduce", n_ok, length(vdirs)))
ok(!identical(run_id_for(sp_pk), run_id_for(within(sp_pk, rm(engine)))),
   "and a PK-Sim spec hashes differently from the same spec read as Simcyp")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
if (fail > 0L) quit(status = 1L)
