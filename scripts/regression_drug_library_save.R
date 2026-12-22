# Regression test for the Drug Library save path (plan phase A1/A3).
# Mirrors the save in R/drug_library.R and asserts that opening a drug and saving
# it unchanged preserves drug_pd(), pd_placeholder, pd_sets and their provenance,
# and that editing or adding a PD set touches only the set being edited.
# Keep this in step with the `out <- list(...)` block in drug_library.R.
#   Rscript scripts/regression_drug_library_save.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
for (f in c("R/config.R", "R/drugs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (cond) "  PASS  " else "  FAIL  ", msg, "\n"); if (!cond) fail <<- fail + 1L }

raw_sets <- function(d) {
  s <- d$pd_sets
  if (is.null(s) || !length(s)) list(c(d$pd, list(id = "default", label = "Default", default = TRUE))) else s
}
set_ids <- function(sets) vapply(sets, function(s) if (is.null(s$id)) "" else s$id, "")

# The form as it loads for one PD set of a drug.
form_for <- function(d, set_id = NULL) {
  s <- drug_pd_set(d, set_id)
  list(dl_name = d$name, dl_short = d$short, dl_antiviral = d$antiviral$name,
       dl_booster = if (is.null(d$booster)) "" else d$booster$name,
       dl_mw = d$antiviral$mw_g_per_mol, dl_engine = d$simcyp_version,
       dl_set_label = s$label, dl_evidence = s$evidence, dl_anchor = s$anchor,
       dl_target = s$target, dl_cohort = if (is.null(s$cohort)) "" else s$cohort,
       dl_prf_source = if (is.null(s$source)) "" else s$source,
       dl_ic50 = s$IC50, dl_emax = s$Emax, dl_hill = s$hill, dl_prf = s$prf,
       dl_eps = s$epsilon, dl_eps_sd = s$epsilon_iiv_sd,
       dl_ref_label = d$efficacy_reference$label, dl_ref_nM = d$efficacy_reference$value_nM,
       dl_refs = paste(unlist(d$references), collapse = "\n"))
}

# Mirror of observeEvent(input$dl_save, ...) in R/drug_library.R, for an existing drug.
save_roundtrip <- function(d, input, set_id, dest) {
  new <- FALSE
  numv <- function(x) if (is.null(x) || is.na(x)) NULL else x
  chr0 <- function(x) if (is.null(x) || !nzchar(x)) NULL else x
  sets <- raw_sets(d)
  i <- match(set_id, set_ids(sets)); if (is.na(i)) i <- 1L
  s <- sets[[i]]
  s$label <- chr0(input$dl_set_label); s$anchor <- input$dl_anchor
  s$target <- input$dl_target; s$evidence <- input$dl_evidence
  s$cohort <- chr0(input$dl_cohort); s$source <- chr0(input$dl_prf_source)
  s$prf_source <- NULL
  if (identical(input$dl_anchor, "effect")) {
    s$epsilon <- numv(input$dl_eps); s$epsilon_iiv_sd <- numv(input$dl_eps_sd)
    s$epsilon_iiv_scale <- if (is.null(s$epsilon_iiv_sd)) NULL else "logit"
    s$Emax <- NULL; s$IC50_nM <- NULL; s$hill <- NULL; s$prf <- NULL
  } else {
    s$Emax <- numv(input$dl_emax); s$IC50_nM <- numv(input$dl_ic50)
    s$hill <- numv(input$dl_hill); s$prf <- numv(input$dl_prf)
    s$epsilon <- NULL; s$epsilon_iiv_sd <- NULL; s$epsilon_iiv_scale <- NULL
  }
  s <- s[!vapply(s, is.null, logical(1))]
  sets[[i]] <- s
  di <- which(vapply(sets, function(x) isTRUE(x$default), logical(1)))
  di <- if (length(di)) di[1] else 1L
  f <- sets[[di]]
  pd_now <- list(target = f$target, Emax = f$Emax, IC50_nM = f$IC50_nM,
                 hill = f$hill, prf = f$prf, prf_source = f$source)
  out <- list(
    id = d$id, name = input$dl_name, short = input$dl_short, status_note = d$status_note,
    antiviral = list(name = input$dl_antiviral, simcyp_compound = "Substrate", mw_g_per_mol = numv(input$dl_mw)),
    booster = if (nzchar(input$dl_booster)) list(name = input$dl_booster, simcyp_compound = "Inhibitor1") else NULL,
    simcyp_version = as.integer(input$dl_engine),
    workspaces = d$workspaces, standard_regimen = d$standard_regimen,
    pd_placeholder = if (new) NULL else d$pd_placeholder,
    pd = pd_now, pd_sets = sets,
    efficacy_reference = list(label = input$dl_ref_label, value_nM = numv(input$dl_ref_nM)),
    references = as.list(Filter(nzchar, trimws(strsplit(input$dl_refs, "\n")[[1]]))))
  out <- out[!vapply(out, is.null, logical(1))]
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(out, file.path(dest, "drug.json"), auto_unbox = TRUE, pretty = TRUE,
                       null = "null", na = "null")
  d2 <- jsonlite::read_json(file.path(dest, "drug.json")); d2$folder <- dest; d2
}

tmp <- file.path(tempdir(), "dl_roundtrip"); unlink(tmp, recursive = TRUE)

cat("\n== 1. open a drug and save it unchanged ==\n")
for (id in names(DRUGS)) {
  d <- DRUGS[[id]]
  d2 <- save_roundtrip(d, form_for(d), drug_pd_default_id(d), file.path(tmp, id))
  ok(identical(drug_pd(d2), drug_pd(d)), sprintf("%s: drug_pd() unchanged", id))
  ok(identical(isTRUE(d2$pd_placeholder), isTRUE(d$pd_placeholder)), sprintf("%s: pd_placeholder preserved", id))
  ok(length(drug_pd_sets(d2)) == length(drug_pd_sets(d)), sprintf("%s: set count preserved", id))
  ok(identical(drug_pd_set(d2)$evidence, drug_pd_set(d)$evidence), sprintf("%s: evidence preserved", id))
  ok(identical(drug_pd_set(d2)$cohort, drug_pd_set(d)$cohort), sprintf("%s: cohort preserved", id))
  ok(identical(drug_pd_set(d2)$anchor, drug_pd_set(d)$anchor), sprintf("%s: anchor preserved", id))
}

cat("\n== 2. a legacy entry (no pd_sets) gains one without changing drug_pd() ==\n")
leg <- DRUGS[["ritonavir"]]
ok(is.null(leg$pd_sets), "ritonavir has no pd_sets in the library")
leg2 <- save_roundtrip(leg, form_for(leg), "default", file.path(tmp, "leg"))
ok(length(leg2$pd_sets) == 1L, "saving writes one explicit set")
ok(identical(drug_pd(leg2), drug_pd(leg)), "drug_pd() still identical")
ok(identical(drug_pd_set(leg2)$evidence, "placeholder"), "placeholder evidence carried into the set")

cat("\n== 3. editing a second set leaves the default untouched ==\n")
d <- DRUGS[["paxlovid"]]
d_two <- d
d_two$pd_sets <- c(raw_sets(d), list(list(id = "alt", label = "Alt set", anchor = "exposure",
                                          target = "production", evidence = "in_vitro",
                                          Emax = 0.9, IC50_nM = 100, hill = 2, prf = 10)))
inp <- form_for(d_two, "alt"); inp$dl_prf <- 12; inp$dl_cohort <- "in vitro, Calu-3"
e2 <- save_roundtrip(d_two, inp, "alt", file.path(tmp, "pax_alt"))
ok(identical(drug_pd(e2), drug_pd(d)), "default set, and so drug_pd(), unchanged")
ok(drug_pd(e2, "alt")$prf == 12, "the edited set took the new prf")
ok(identical(drug_pd_set(e2, "alt")$cohort, "in vitro, Calu-3"), "the edited set took the new cohort")
ok(identical(drug_pd_set(e2)$source, drug_pd_set(d)$source), "default set's source untouched")

cat("\n== 4. switching a set to the effect anchor clears the exposure values ==\n")
inp2 <- form_for(d_two, "alt"); inp2$dl_anchor <- "effect"; inp2$dl_eps <- 0.52; inp2$dl_eps_sd <- NA
e3 <- save_roundtrip(d_two, inp2, "alt", file.path(tmp, "pax_eff"))
s3 <- drug_pd_set(e3, "alt")
ok(identical(s3$anchor, "effect"), "anchor stored as effect")
ok(s3$epsilon == 0.52, "epsilon stored")
ok(is.na(s3$IC50) && is.na(s3$prf), "IC50 and prf cleared, not left behind")
ok(is.null(e3$pd_sets[[2]]$epsilon_iiv_scale), "no IIV scale written when no SD was given")
ok(drug_pd_ready(e3, "alt"), "effect set is ready")
ok(identical(drug_pd(e3), drug_pd(d)), "default set still unchanged")

unlink(tmp, recursive = TRUE)
cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
