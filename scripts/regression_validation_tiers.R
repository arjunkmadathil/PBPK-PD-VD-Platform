# Regression test for validated-vs-exploratory model selection.
#
# Sections 8, 9 and parts of 11-13 are about remdesivir and its two DisCoVeRy
# registry entries, which were PARKED on 2026-12-05 (parked/remdesivir/). They are
# kept and SKIPPED rather than deleted, so moving the drug and the two entries back
# restores their coverage with them. See parked/README.md.
#
# The platform must not offer every VD model for every molecule: a PD parameter
# fitted with one model is an assumption inside any other. These assertions pin
# down which combinations are called validated, which are exploratory, which are
# structurally unavailable, and that none of it changed a stored run id.
#   Rscript scripts/regression_validation_tiers.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
for (f in c("R/config.R", "R/drugs.R", "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }
skip <- function(msg) cat("  SKIP  ", msg, "\n")
tier <- function(m, s) vd_validation(m, s)$tier
why  <- function(m, s) vd_validation(m, s)$why

ref <- VD_SPEC
zh  <- vd_load_model("zhang_tcle_immune")
pax <- drug_get("paxlovid")
rit <- drug_get("ritonavir")

# Is remdesivir on the platform? Parking it moves both the drug entry and the two
# DisCoVeRy registry entries out of the scan, and every one of them is needed for
# those assertions to mean anything, so they are gated together.
have_rem <- "remdesivir" %in% names(DRUGS) &&
  all(c("discovery_vk", "discovery_vk_highvl") %in% vd_model_ids())
rem <- if (have_rem) drug_get("remdesivir") else NULL

cat("\n== 1. the reference combination is the validated one ==\n")
ok(tier(ref, drug_pd_set(pax)) == "validated",
   "nirmatrelvir's fitted PD set with the model it was fitted with is validated")
ok(grepl("fitted together with", why(ref, drug_pd_set(pax))),
   "and says so, naming the cohort")
ok(vd_is_validated(ref, drug_pd_set(pax)), "vd_is_validated() agrees")

cat("\n== 2. carrying a fitted PD set to another model is exploratory, not validated ==\n")
# isolate the transfer rule from the process mismatch: same values, infection target
pax_moved <- drug_pd_set(pax); pax_moved$target <- "infection"; pax_moved$anchor <- "effect"
pax_moved$epsilon <- 0.5
ok(tier(zh, pax_moved) == "exploratory",
   "PD values fitted with ng_reference are exploratory on the Zhang model")
ok(grepl("fitted with 'ng_reference', not with", why(zh, pax_moved)),
   "the reason names the model they were fitted with")

cat("\n== 3. a process mismatch is unavailable, not merely exploratory ==\n")
ok(tier(zh, drug_pd_set(pax)) == "unavailable",
   "a production-acting set on an infection-acting model is unavailable")
ok(grepl("act on production.*applies the antiviral to infection", why(zh, drug_pd_set(pax))),
   "the reason names both processes")
ok(tier(ref, NULL) == "unavailable", "no PD set selected is unavailable")

cat("\n== 4. a missing anchor form is unavailable ==\n")
exp_inf <- list(id = "x", anchor = "exposure", target = "infection",
                Emax = 0.9, IC50 = 50, hill = 2, prf = 1, MW = 499.5,
                evidence = "literature", fitted_with_model = "zhang_tcle_immune")
ok(tier(zh, exp_inf) == "unavailable",
   "an exposure-anchored set on a class with no exposure form is unavailable")
ok(grepl("no exposure-anchored form", why(zh, exp_inf)), "and says which form is missing")

cat("\n== 5. placeholder PD values can never be validated ==\n")
ok(isTRUE(rit$pd_placeholder), "ritonavir is still flagged as a placeholder entry")
ok(drug_pd_set(rit)$evidence == "placeholder", "its PD set carries evidence 'placeholder'")
ok(tier(ref, drug_pd_set(rit)) == "exploratory",
   "ritonavir on the reference model is exploratory, not validated")
ok(grepl("placeholders copied from another drug", why(ref, drug_pd_set(rit))),
   "the reason says the values are not this drug's")
# it must stay runnable: a stored ritonavir outcome run exists and must reproduce
ok(tier(ref, drug_pd_set(rit)) != "unavailable",
   "and it is NOT made unavailable, so the stored ritonavir run can still be re-run")

cat("\n== 6. a set with no recorded provenance is exploratory ==\n")
noprov <- drug_pd_set(pax); noprov$fitted_with_model <- NULL
ok(tier(ref, noprov) == "exploratory", "no fitted_with_model means no validated claim")
ok(grepl("do not record which", why(ref, noprov)), "and the reason says why")

cat("\n== 7. sorting the registry into tiers ==\n")
tp <- vd_models_by_tier(drug_pd_set(pax))
ok(identical(unname(tp$validated), "ng_reference"),
   "for nirmatrelvir only the reference model is validated")
ok("zhang_tcle_immune" %in% unname(tp$unavailable),
   "the Zhang model is unavailable for it (different process)")
ok(length(tp$exploratory) == 0L, "and nothing is merely exploratory")
ok(all(names(tp$validated) == ref$label), "tier entries are named by model label, for the selector")
ok(setequal(unlist(unname(tp), use.names = FALSE), vd_model_ids()),
   "every registry entry lands in exactly one tier")
tn <- vd_models_by_tier(NULL)
ok(length(tn$validated) == 0L && length(tn$unavailable) == length(vd_model_ids()),
   "with no PD set, nothing is validated")

cat("\n== 8. the remdesivir entry ==\n")
if (!have_rem) skip("remdesivir is parked (parked/remdesivir/): nothing to check") else local({
  ok(!is.null(rem) && rem$id == "remdesivir", "remdesivir loads from the drug library")
  sets <- drug_pd_sets(rem)
  ok(length(sets) == 3L, "it carries three PD parameter sets")
  ok(setequal(names(sets), c("discovery_52", "discovery_80_highvl", "neant_22")),
     "the all-patient 52%, the high-viral-load 80% and the joint-model 22%")
  ok(drug_pd_default_id(rem) == "discovery_52", "the 52% DisCoVeRy estimate is the default")
  ok(abs(sets$discovery_52$epsilon - 0.52) < 1e-12, "epsilon is 0.52")
  ok(identical(sets$discovery_52$epsilon_ci, c(0.35, 0.69)), "with the published 95% CI")
  ok(abs(sets$neant_22$epsilon - 0.22) < 1e-12, "the sensitivity bound is 0.22")
  ok(all(vapply(sets, function(s) s$anchor, "") == "effect"),
     "both sets are effect-anchored: there is no concentration-effect term to store")
  ok(all(is.na(c(sets$discovery_52$IC50, sets$discovery_52$prf))),
     "and neither carries an IC50 or a prf")
  ok(all(vapply(sets, function(s) s$epsilon_iiv_scale, "") == "logit"),
     "variability on epsilon is recorded on the logit scale")
  ok(drug_pd_ready(rem, "discovery_52") && drug_pd_ready(rem, "neant_22"),
     "both sets are complete enough to simulate")
  ok(isTRUE(sets$discovery_52$active_moiety$surrogate),
     "plasma remdesivir is recorded as a surrogate for the active species")
})

cat("\n== 9. remdesivir's default set now has a validated model, and only one ==\n")
# Phase D4: the DisCoVeRy entry it was fitted with is in the registry, so the
# default 52% set is a validated combination. The sensitivity set is deliberately
# NOT: the same structure, but its own fitted R0, delta and p, which this entry
# does not carry. Full detail in parked/remdesivir/scripts/validate_discovery_vk.R.
if (!have_rem) skip("remdesivir and both DisCoVeRy entries are parked") else local({
  tr <- vd_models_by_tier(drug_pd_set(rem))
  ok(identical(unname(tr$validated), "discovery_vk"),
     "discovery_vk is the one validated entry for the 52% DisCoVeRy effect")
  ok("ng_reference" %in% unname(tr$exploratory),
     "the reference model is still offered, as exploratory")
  ok(grepl("fitted with 'discovery_vk'", why(ref, drug_pd_set(rem))),
     "and the reason names the model it should have been run with")
  ok(tier(zh, drug_pd_set(rem)) == "unavailable",
     "the Zhang model is unavailable (remdesivir acts on production)")
  t22 <- vd_models_by_tier(drug_pd_set(rem, "neant_22"))
  ok(length(t22$validated) == 0L && "discovery_vk" %in% unname(t22$exploratory),
     "the 22% sensitivity set has no validated model: it was fitted with its own joint model")
  # the new entry must not become available to a drug it says nothing about
  ok(tier(vd_load_model("discovery_vk"), drug_pd_set(pax)) == "unavailable",
     "and nirmatrelvir's exposure-anchored set cannot use it at all")
  # Phase D5: the high-viral-load subgroup is a SEPARATE fit of the same model, so the
  # two DisCoVeRy entries must not validate each other's PD set. Detail in
  # parked/remdesivir/scripts/validate_discovery_vk_highvl.R.
  hv <- vd_load_model("discovery_vk_highvl")
  s80 <- drug_pd_set(rem, "discovery_80_highvl")
  ok(identical(unname(vd_models_by_tier(s80)$validated), "discovery_vk_highvl"),
     "the 80% subgroup set is validated with the subgroup entry, and only with it")
  ok(tier(hv, drug_pd_set(rem)) == "exploratory" && tier(ref, s80) == "exploratory",
     "neither DisCoVeRy entry validates the other's PD set: same model, two populations")
  ok(tier(hv, drug_pd_set(pax)) == "unavailable",
     "and the subgroup entry is unavailable to nirmatrelvir as well")
})

cat("\n== 10. none of this changed a stored result ==\n")
vdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$vd_runs_dir), recursive = FALSE)
vdirs <- vdirs[file.exists(file.path(vdirs, "results.rds"))]
n_ok <- sum(vapply(vdirs, function(x) {
  s <- readRDS(file.path(x, "results.rds"))$spec
  isTRUE(try(identical(vd_run_id_for(s), basename(x)), silent = TRUE))
}, logical(1)))
ok(n_ok == length(vdirs), sprintf("stored outcome run ids: %d of %d reproduce", n_ok, length(vdirs)))

pdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
pdirs <- pdirs[file.exists(file.path(pdirs, "spec.json"))]
repro <- vapply(pdirs, function(x)
  isTRUE(try(identical(run_id_for(jsonlite::read_json(file.path(x, "spec.json"))), basename(x)),
             silent = TRUE)), logical(1))
# PRE-EXISTING, and not introduced by any change in this session: run_id_for() once
# hashed the run label and later stopped, which orphaned the PBPK runs that were
# made with a non-empty label before that change. Verified by running the same check
# with the code in deploy/PBPK-PD-VD-Platform, which predates it: the same 5 fail.
# They are still loadable from the Stored runs page; they just never hit the cache.
# They are NOT renamed to their new ids, because one of them is referenced by path
# inside a stored outcome run whose own id hashes that path.
known_orphans <- c("281b5d3eeff0", "52d0d5f223f5", "b54a3e8f93db", "e3fcf24e04d9", "f9703cc439f4")
bad <- basename(pdirs[!repro])
ok(setequal(bad, intersect(known_orphans, basename(pdirs))),
   sprintf("stored PBPK run ids: %d of %d reproduce; the %d that do not are the known label-era runs",
           sum(repro), length(pdirs), length(bad)))
ok(all(repro[!basename(pdirs) %in% known_orphans]),
   "every PBPK run outside that set reproduces")

# adding a drug must not perturb the reference drug's hashed PD shape
ok(identical(names(drug_pd(pax)), c("Emax", "IC50", "hill", "prf", "MW", "target")),
   "drug_pd() still returns exactly the six hashed fields")
ok(identical(drug_pd(pax), list(Emax = 0.999, IC50 = 43.6, hill = 3.16, prf = 79.3,
                                MW = 499.5, target = "production")),
   "and nirmatrelvir's values are unchanged")

cat("\n== 11. the note under the model selector says why nothing is offered ==\n")
# vd_model_note_ui() is the note's whole logic, pulled out of the renderUI so it can
# be checked here. The gap being pinned: when NOTHING is validated and the opt-in box
# is ticked, the branch used to return the warning alone, so the page promised that
# the "cannot be used at all" reasons were listed below and then listed none.
suppressMessages(library(shiny)); suppressMessages(library(bslib)); source("R/vd_ui.R")
txt <- function(x) gsub("\\s+", " ", gsub("<[^>]*>", " ", as.character(htmltools::tagList(x))))

# an effect-anchored set acting on infection that no entry was fitted with: the two
# production-acting entries are a structural mismatch, Zhang's is a transfer
none_fit <- list(id = "x", label = "x", anchor = "effect", target = "infection",
                 epsilon = 0.5, epsilon_iiv_sd = NA_real_, MW = 500, evidence = "preclinical")
tn <- vd_models_by_tier(none_fit)
# Every production-acting entry cannot be driven by it at all; Zhang's can, as a
# transfer, because it is the one infection-acting entry. The counts are derived from
# the registry rather than hard-coded, so adding or parking an entry changes nothing
# here.
n_un <- length(tn$unavailable)
ok(!length(tn$validated) && n_un == length(vd_model_ids()) - 1L &&
   length(tn$exploratory) == 1L,
   sprintf("fixture: nothing validated, %d entries unavailable, one exploratory", n_un))

s <- txt(vd_model_note_ui(tn, TRUE, none_fit))
ok(grepl("No viral-dynamics model in the registry was fitted", s),
   "with the box ticked the note still opens with the warning")
ok(all(vapply(names(tn$unavailable),
              function(lab) grepl(lab, s, fixed = TRUE), logical(1))),
   "and now names every entry that cannot be used at all")
ok(lengths(regmatches(s, gregexpr("cannot be used with these PD values at all", s)))[[1]] == n_un,
   "one reason per unavailable entry")
# the reason often opens with the model's own label ("<label> has no exposure-anchored
# form ..."); the heading already carries it, so it is stripped there. Checked against
# an exposure-anchored set on the Zhang entry, which has no exposure form and so is
# the case that produces that wording. The tier list is built here rather than taken
# from a drug, so this holds whatever is in the registry.
one_un <- list(validated = character(), exploratory = character(),
               unavailable = stats::setNames("zhang_tcle_immune", zh$label))
sx <- txt(vd_model_note_ui(one_un, TRUE, exp_inf))
ok(grepl(paste0(zh$label, " cannot be used with these PD values at all: has no exposure-anchored"),
         sx, fixed = TRUE),
   "and the label is not repeated inside its own reason")

# all three unavailable: the wording that promised reasons below must deliver them
all_un <- list(validated = character(), exploratory = character(),
               unavailable = c(tn$unavailable, tn$exploratory))
s2 <- txt(vd_model_note_ui(all_un, TRUE, none_fit))
ok(grepl("the reasons are listed below", s2) &&
   lengths(regmatches(s2, gregexpr("cannot be used", s2)))[[1]] == length(all_un$unavailable),
   "when none can be used the promised reasons are actually rendered")

# unticked, nothing validated: the invitation to tick, and no per-model reasons
s3 <- txt(vd_model_note_ui(tn, FALSE, none_fit))
ok(grepl("Tick the box above", s3) && grepl("1 could be used", s3) &&
   !grepl("cannot be used", s3),
   "with the box unticked it invites ticking and lists no reasons")

# something validated and something unavailable: unchanged behaviour. Nirmatrelvir's
# own fitted set is that case for any registry -- the reference entry is validated and
# every infection-acting entry is a structural mismatch -- so this no longer depends on
# which drugs are on the platform.
tv <- vd_models_by_tier(drug_pd_set(pax))
ok(length(tv$validated) == 1L && length(tv$unavailable) >= 1L,
   sprintf("fixture: nirmatrelvir's fitted set has one validated and %d unavailable entries",
           length(tv$unavailable)))
ok(grepl("cannot be used with these PD values at all", txt(vd_model_note_ui(tv, TRUE, drug_pd_set(pax)))),
   "a validated entry does not suppress the unavailable reasons")
ok(grepl("not fitted with these PD values and hidden",
         txt(vd_model_note_ui(tv, FALSE, drug_pd_set(pax)))),
   "and with the box unticked it just counts what is hidden")
ok(is.null(vd_model_note_ui(list(validated = "a", exploratory = character(),
                                 unavailable = character()), TRUE, NULL)),
   "nothing to say when every entry is validated")

cat("\n== 12. running without a PBPK profile (effect-anchored PD only) ==\n")
# Phase D6. An effect-anchored set reads no concentrations, so the profile was only
# ever supplying the drug and the course length. A spec may now name the drug instead.
#
# These assertions are about the SHAPE of such a spec -- what counts as window-only,
# where its drug comes from, how it hashes -- and none of them loads a drug or a model,
# so the ids here are opaque strings. The fixture names drugs that are on the platform
# anyway, so nothing dangles. Since remdesivir was parked no drug on the platform has
# an effect-anchored set, which the last assertion in this section records: the path is
# dormant, not removed.
w <- list(drug = "paxlovid", host = "HV", day_after_onset = 3,
          trt_len_days = 10, n = 100L, seed = 2025, label = "",
          incub_median = 5, incub_vary = TRUE, pd_set = drug_pd_default_id(pax),
          model = "ng_reference")
p <- list(pbpk_run_dir = file.path(app_dir(), APP_CONFIG$runs_dir, "x"), host = "HV",
          day_after_onset = 3, trt_len_days = 5, n = 100L, seed = 2025)
ok(vd_spec_window_only(w) && !vd_spec_window_only(p),
   "a spec with no pbpk_run_dir is window-only; one with a profile is not")
ok(identical(spec_vd_drug(w), "paxlovid"),
   "the drug of a window-only run comes from the spec itself")
ok(grepl("must name its drug", tryCatch({ spec_vd_drug(list()); "" },
                                        error = function(e) conditionMessage(e))),
   "and a window-only spec with no drug is refused rather than guessed")
pk0 <- vd_pk_window_only()
ok(length(pk0$profiles) == 1L && all(pk0$profiles[[1]]$C_nM == 0),
   "the stand-in PK profile is flat zero: it carries a window, not an exposure")

# the run id must separate the two kinds of run, and must not disturb stored ids
ok(nchar(vd_run_id_for(w)) == 12L, "a window-only spec hashes to a run id")
w2 <- w; w2$drug <- "ritonavir"; w2$pd_set <- NULL
ok(!identical(vd_run_id_for(w), vd_run_id_for(w2)), "the drug is part of that id")
w3 <- w; w3$trt_len_days <- 5
ok(!identical(vd_run_id_for(w), vd_run_id_for(w3)), "and so is the course length")
# the real check that nothing moved is section 10, which re-hashes every stored run

# What the Simulation page offers. The sentinel is only added to the profile selector
# when some drug on the platform has an effect-anchored set; with remdesivir parked
# there is none, so the control is hidden and this path cannot be reached from the UI.
wo <- vd_window_only_drugs()
ok(identical(unname(wo), if (have_rem) "remdesivir" else character(0)),
   sprintf("the no-profile option is offered for %s",
           if (length(wo)) paste(unname(wo), collapse = ", ")
           else "no drug: remdesivir was the only effect-anchored one"))
ok(all(vapply(unname(wo), function(id)
        any(vapply(drug_pd_sets(DRUGS[[id]]), function(s) identical(s$anchor, "effect"), TRUE)),
      logical(1))),
   "and every drug it does offer has an effect-anchored set")

cat("\n== 13. the treatment-start slider range comes from the entry ==\n")
ok(identical(VD_SPEC$start_max_days, 7),
   "the reference model keeps 7 days, the value the slider has always had")
if (!have_rem) skip("both DisCoVeRy entries, the only ones that raise it, are parked") else
  ok(identical(vd_load_model("discovery_vk")$start_max_days, 14) &&
     identical(vd_load_model("discovery_vk_highvl")$start_max_days, 14),
     "both DisCoVeRy entries allow 14, so their day-9 scenario is reachable from the page")
ok(identical(vd_load_model("zhang_tcle_immune")$start_max_days, 7),
   "an entry that does not state a maximum gets the default of 7")

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
if (fail > 0L) quit(status = 1L)
