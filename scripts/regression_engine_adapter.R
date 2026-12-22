# Regression test for the PBPK engine adapter (Phase G, Stage 1).
#
# The point of this script is that adding a second PBPK engine changed NOTHING about
# the engine the platform actually runs on. Two claims are pinned:
#   1. every stored run id still reproduces, PBPK and outcome alike;
#   2. naming the reference engine explicitly hashes exactly as not naming it, so a
#      spec written today and one written before engines existed share an id.
# Plus the shape of the registry, the availability report, and the stored results
# contract in docs/pbpk_engine_contract.md.
#   Rscript scripts/regression_engine_adapter.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/engines.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }
skip <- function(msg) cat("  SKIP  ", msg, "\n")

cat("\n== 1. the reference engine is Simcyp, and an absent field means it ==\n")
ok(identical(PBPK_DEFAULT_ENGINE, "simcyp"), "PBPK_DEFAULT_ENGINE is 'simcyp'")
ok(identical(spec_engine(list()), "simcyp"),
   "a spec with no engine field resolves to Simcyp (every run made before this existed)")
ok(identical(spec_engine(list(engine = "")), "simcyp"), "and so does an empty one")
ok(identical(spec_engine(list(engine = "pksim")), "pksim"), "a named engine is taken as given")
ok(identical(unname(pbpk_engine_choices())[1], "simcyp"),
   "the selector offers the reference engine first")
ok(all(vapply(names(DRUGS), function(i) identical(drug_pbpk_engine(DRUGS[[i]]), "simcyp"), TRUE)),
   "every drug in the library is a Simcyp drug today")

cat("\n== 2. the registry is data only, and complete ==\n")
need <- c("id", "label", "short", "vendor", "model_ext", "model_label", "model_dirs",
          "model_recursive", "worker_file", "worker_fn", "r_packages", "install_note", "note")
ok(length(PBPK_ENGINES) >= 2L, sprintf("%d engines are registered", length(PBPK_ENGINES)))
ok(all(vapply(PBPK_ENGINES, function(e) all(need %in% names(e)), TRUE)),
   "every entry carries every required field")
ok(all(vapply(names(PBPK_ENGINES), function(i) identical(PBPK_ENGINES[[i]]$id, i), TRUE)),
   "and its id matches its name in the registry")
ok(!any(vapply(PBPK_ENGINES, function(e) any(vapply(e, is.function, TRUE)), TRUE)),
   "no entry carries a function: the worker is named, not embedded")
ok(grepl("No PBPK engine", tryCatch({ pbpk_engine("nonesuch"); "" },
                                    error = function(e) conditionMessage(e))),
   "an unknown engine id fails with a clear message rather than falling back silently")

cat("\n== 3. availability is reported honestly, with a reason ==\n")
av_s <- pbpk_engine_available("simcyp")
av_p <- pbpk_engine_available("pksim")
ok(is.logical(av_s$ok) && is.character(av_s$why), "the report is list(ok, why)")
ok(isTRUE(av_s$ok) || grepl("Simcyp|RSQLite", av_s$why),
   "Simcyp is either available or the reason names the package that is missing")
if (isTRUE(av_p$ok)) {
  ok(file.exists("R/pksim_worker.R"), "PK-Sim reports available, so its worker must exist")
} else {
  ok(nzchar(av_p$why), "PK-Sim reports unavailable with a reason stated")
  ok(grepl("ospsuite|rSharp|pksim_worker", av_p$why),
     "and the reason names the missing packages or the unwritten worker")
}
ok(grepl("not available", names(pbpk_engine_choices())[2]) == !isTRUE(av_p$ok),
   "the selector label says 'not available' exactly when it is not")

cat("\n== 4. naming the reference engine changes no run id ==\n")
# This is the whole safety argument for Stage 1. The hash must be blind to an engine
# field that says 'simcyp', because no stored spec has one.
pdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
pdirs <- pdirs[file.exists(file.path(pdirs, "spec.json"))]
ok(length(pdirs) > 0L, sprintf("%d stored PBPK runs found to check", length(pdirs)))
# Only the Simcyp specs: the claim is about the REFERENCE engine's field being
# dropped from the key. Naming simcyp on a spec that genuinely ran on another
# engine should of course change its id -- that is the next assertion.
sdirs <- pdirs[vapply(pdirs, function(x)
  identical(spec_engine(jsonlite::read_json(file.path(x, "spec.json"))), PBPK_DEFAULT_ENGINE),
  logical(1))]
same <- vapply(sdirs, function(x) {
  s <- jsonlite::read_json(file.path(x, "spec.json"))
  s2 <- s; s2$engine <- "simcyp"
  isTRUE(try(identical(run_id_for(s), run_id_for(s2)), silent = TRUE))
}, logical(1))
ok(length(sdirs) > 0L && all(same),
   sprintf("adding engine='simcyp' leaves the id unchanged for all %d stored Simcyp specs",
           length(sdirs)))
diff <- vapply(sdirs, function(x) {
  s <- jsonlite::read_json(file.path(x, "spec.json"))
  s2 <- s; s2$engine <- "pksim"
  isTRUE(try(!identical(run_id_for(s), run_id_for(s2)), silent = TRUE))
}, logical(1))
ok(all(diff), "while a DIFFERENT engine always changes it: two engines cannot share a cache entry")
# And the reverse, now that a non-Simcyp run exists to check it on.
odirs <- setdiff(pdirs, sdirs)
if (!length(odirs)) skip("no non-Simcyp run stored yet") else {
  rev_ok <- vapply(odirs, function(x) {
    s <- jsonlite::read_json(file.path(x, "spec.json"))
    s2 <- s; s2$engine <- PBPK_DEFAULT_ENGINE
    isTRUE(try(!identical(run_id_for(s), run_id_for(s2)), silent = TRUE))
  }, logical(1))
  ok(all(rev_ok), sprintf("and re-reading a non-Simcyp run as Simcyp changes its id too (%d checked)",
                          length(odirs)))
}

cat("\n== 5. no stored run id moved ==\n")
repro <- vapply(pdirs, function(x)
  isTRUE(try(identical(run_id_for(jsonlite::read_json(file.path(x, "spec.json"))), basename(x)),
             silent = TRUE)), logical(1))
# the same five pre-existing label-era orphans pinned in regression_validation_tiers.R
known_orphans <- c("281b5d3eeff0", "52d0d5f223f5", "b54a3e8f93db", "e3fcf24e04d9", "f9703cc439f4")
bad <- basename(pdirs[!repro])
ok(setequal(bad, intersect(known_orphans, basename(pdirs))),
   sprintf("stored PBPK run ids: %d of %d reproduce; the %d that do not are the known label-era runs",
           sum(repro), length(pdirs), length(bad)))

vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs),
   sprintf("stored outcome run ids: %d of %d reproduce (the engine is not part of their key)",
           n_ok, length(vdirs)))

cat("\n== 6. the model file is addressed engine-agnostically ==\n")
s1 <- jsonlite::read_json(file.path(pdirs[1], "spec.json"))
ok(identical(spec_model_file(s1), s1$workspace),
   "spec_model_file() is the spec's `workspace` field, whatever the engine")
ok(length(pbpk_engine_models("simcyp", app_dir())) == length(list_workspaces()),
   "the registry finds exactly the workspaces list_workspaces() has always found")
ok(identical(list_engine_models("simcyp", "paxlovid"), list_workspaces(drug = "paxlovid")),
   "and for the reference engine list_engine_models() delegates to it unchanged")
pk_all <- pbpk_engine_models("pksim", app_dir())
ok(all(grepl("\\.pkml$", pk_all)),
   sprintf("the PK-Sim registry finds only .pkml files (%d found)", length(pk_all)))
pk_pax <- list_engine_models("pksim", "paxlovid")
ok(length(pk_pax) == 1L && grepl("^Ritonavir", names(pk_pax)[1]),
   sprintf("Paxlovid declares exactly one PK-Sim model and it is the one offered (%s)",
           paste(names(pk_pax), collapse = ", ")))
ok(setequal(basename(drug_pbpk_model_names(drug_get("paxlovid"), "pksim")), basename(names(pk_pax))),
   "the declared list and the offered list are the same set")

cat("\n== 7. stored results still satisfy the documented contract ==\n")
# docs/pbpk_engine_contract.md section 3. A second engine must produce this shape;
# the shape is only a contract if the engine we have actually meets it.
r <- readRDS(file.path(pdirs[which(file.exists(file.path(pdirs, "results.rds")))[1]], "results.rds"))
ok(all(c("profiles", "pk", "demo", "spec", "applied", "meta") %in% names(r)),
   "a stored result carries profiles, pk, demo, spec, applied and meta")
ok(all(c("id", "series", "time", "conc") %in% names(r$profiles)),
   "profiles has id, series, time and conc")
ok(all(r$profiles$series %in% c("sub_inh", "sub_noinh", "inh")),
   "and only the three contract series names")
ok("sub_inh" %in% r$profiles$series, "including sub_inh, the series the PD-VD layer reads")
ok(all(c("setting", "set_ok", "engine_value") %in% names(r$applied)),
   "applied records setting, set_ok and engine_value")
ok(all(c("sim_secs", "n_sub", "finished") %in% names(r$meta)),
   "meta records sim_secs, n_sub and finished")
ok("id" %in% names(r$demo), "demo is keyed by subject id")

cat("\n== 8. the contract is written down ==\n")
ok(file.exists("docs/pbpk_engine_contract.md"), "docs/pbpk_engine_contract.md exists")
doc <- paste(readLines("docs/pbpk_engine_contract.md", warn = FALSE), collapse = "\n")
ok(all(vapply(c("sub_inh", "sub_noinh", "inh"), function(x) grepl(x, doc, fixed = TRUE), TRUE)),
   "and documents all three series names")
ok(grepl("worker_fn", doc, fixed = TRUE) && grepl("results.rds", doc, fixed = TRUE),
   "and both halves of the contract: how a worker is found, and what it must write")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
if (fail > 0L) quit(status = 1L)
