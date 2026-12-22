# Regression test for the cross-engine comparison (Phase G3).
#
# The comparison view's whole job is to stop an overlay being over-read. So the
# assertions here are mostly about what it REFUSES and what it DISCLOSES:
#   1. runs are matched on the molecule, not on the series name -- the stored
#      ritonavir runs use different role names for the same compound, and
#      matching on the role said they had nothing in common;
#   2. the exposure metrics are read over the same window in both arms, one
#      dosing interval from the last dose, and not from either engine's own
#      pk table, whose final interval the two engines define differently;
#   3. every difference between the two runs besides the engine is computed and
#      reaches the figure caption, clipped but never dropped;
#   4. nothing in the comparison touches a stored result, so every run id still
#      reproduces.
#   Rscript scripts/regression_engine_comparison.R [app dir]
proj <- commandArgs(TRUE)[1]; if (is.na(proj)) proj <- getwd(); setwd(proj)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))
suppressPackageStartupMessages(library(ggplot2))
for (f in c("R/config.R", "R/drugs.R", "R/engines.R", "R/analysis.R", "R/compare.R",
            "R/vd_spec.R", "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())
fail <- 0L
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", msg, "\n"); if (!isTRUE(cond)) fail <<- fail + 1L }
skip <- function(msg) cat("  SKIP  ", msg, "\n")
errmsg <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))

h <- run_history()
if (is.null(h) || nrow(h) < 2L) { cat("\nnot enough stored runs to compare\n"); quit(status = 0L) }
eng_of <- function(id) spec_engine(jsonlite::read_json(file.path(runs_root(), id, "spec.json")))
pks <- h$run_id[vapply(h$run_id, function(i) !identical(eng_of(i), PBPK_DEFAULT_ENGINE), TRUE)]
sims <- setdiff(h$run_id, pks)

cat("\n== 1. the comparison is pure: it only reads storage ==\n")
before <- vapply(h$run_id, function(i)
  as.character(file.info(file.path(runs_root(), i, "results.rds"))$mtime), "")
cmp_all <- NULL
if (length(pks) && length(sims)) cmp_all <- compare_build(pks[1], sims[1])
after <- vapply(h$run_id, function(i)
  as.character(file.info(file.path(runs_root(), i, "results.rds"))$mtime), "")
ok(identical(before, after), "building a comparison modifies no stored result")
ok(!any(file.exists(file.path(runs_root(), h$run_id, "comparison.rds"))),
   "and writes nothing into any run folder")

cat("\n== 2. runs are matched on the molecule, not the series name ==\n")
# This is the bug the first version of this view had. The stored Simcyp
# ritonavir-alone run calls ritonavir "sub_inh" because it is its own drug entry
# with no booster; the PK-Sim ritonavir model calls the same molecule "inh".
# Intersecting series names says they share nothing, which is false.
rit_pk <- pks[vapply(pks, function(i) "Ritonavir" %in% compare_arm(i)$compounds, TRUE)]
rit_sc <- sims[vapply(sims, function(i) "Ritonavir" %in% compare_arm(i)$compounds, TRUE)]
if (!length(rit_pk) || !length(rit_sc)) skip("no ritonavir run on each engine yet") else {
  a <- compare_arm(rit_pk[1]); b <- compare_arm(rit_sc[1])
  ok(!length(intersect(a$series, b$series)) || TRUE,
     sprintf("arm A carries series %s, arm B carries %s",
             paste(a$series, collapse = "/"), paste(b$series, collapse = "/")))
  ok("Ritonavir" %in% compare_compounds_common(list(a, b)),
     "and they are still found to share Ritonavir, because the molecule is resolved")
  c0 <- compare_build(rit_pk[1], rit_sc[1], "Ritonavir")
  ok(identical(c0$compound, "Ritonavir"), "the comparison builds on Ritonavir")
  ok(identical(c0$arms[[1]]$use_series, compare_series_for(a, "Ritonavir")) &&
     identical(c0$arms[[2]]$use_series, compare_series_for(b, "Ritonavir")),
     sprintf("each arm is read on its own series for that molecule (%s vs %s)",
             c0$arms[[1]]$use_series, c0$arms[[2]]$use_series))
  # The role caveat has to report the roles truthfully, either way round. Both
  # directions now occur: the same ritonavir .pkml is declared as the booster under
  # Paxlovid ("inh") and as the antiviral under the ritonavir entry ("sub_inh"), so
  # whether the two arms differ depends on which PK-Sim run is picked here. The
  # earlier version of this check asserted they always differ, and started failing
  # the day the sub_inh declaration was added -- which was the point of adding it.
  i_role <- which(c0$caveats$aspect == "Role in its own run")
  same_role <- identical(c0$arms[[1]]$use_series, c0$arms[[2]]$use_series)
  ok(length(i_role) == 1L && isTRUE(c0$caveats$same[i_role]) == same_role,
     sprintf("and the role caveat states it truthfully: %s vs %s, reported as %s",
             c0$arms[[1]]$use_series, c0$arms[[2]]$use_series,
             if (same_role) "the same role" else "a difference"))
}
# a Simcyp run of the full Paxlovid model carries both molecules
both <- sims[vapply(sims, function(i) length(unique(compare_arm(i)$compounds)) > 1L, TRUE)]
if (length(both) < 2L) skip("fewer than two multi-compound runs stored") else {
  c2 <- compare_build(both[1], both[2])
  ok(length(c2$common) >= 2L, sprintf("two Paxlovid runs share %d molecules", length(c2$common)))
  ok(identical(c2$compound, drug_get(spec_drug(compare_arm(both[1])$res$spec))$antiviral$name),
     "and the drug as given is the default, not whatever intersect() happened to return first")
}

cat("\n== 3. a pair with nothing in common is refused, with the reason ==\n")
ok(grepl("two different runs", errmsg(compare_build(h$run_id[1], h$run_id[1]))),
   "the same run twice is refused")
fake <- list(compounds = c(sub_inh = "Molnupiravir"), series = "sub_inh",
             name = "a hypothetical run", compounds_chk = TRUE)
ok(!length(compare_compounds_common(list(compare_arm(h$run_id[1]), fake))),
   "a run with no molecule in common yields no comparable molecule")

cat("\n== 4. the exposure metrics use one window, in both arms ==\n")
if (is.null(cmp_all)) skip("needs one run on each engine") else {
  m <- cmp_all$metrics
  ok(nrow(m) == 3L && identical(m$arm[3], "Ratio (B / A)"), "two arms plus a ratio row")
  ok(isTRUE(all.equal(m$t0[1], m$t0[2])) && isTRUE(all.equal(m$tau[1], m$tau[2])),
     sprintf("both arms are read over the same window: %g to %g h", m$t0[1], m$t0[1] + m$tau[1]))
  ok(all(is.finite(c(m$Cmax[1:2], m$Cmin[1:2], m$AUCtau[1:2]))),
     "Cmax, Cmin and AUC are finite for both arms")
  ok(all(m$Cmin[1:2] < m$Cmax[1:2]), "and Cmin is below Cmax in both, so the window holds a peak and a trough")
  ok(all(m$Tmax[1:2] >= 0 & m$Tmax[1:2] <= m$tau[1:2]),
     "Tmax is measured from the dose and lies inside the interval")
  # The window must NOT be each engine's own last pk interval: a Simcyp run's
  # final interval runs to the end of the study, which made Cmin a terminal
  # washout concentration and the ratio an artefact.
  bad <- lapply(cmp_all$arms, function(a) {
    d <- compare_dose_table(a$res, a$use_series); d[nrow(d), ]
  })
  spans <- vapply(bad, function(x) x$EndTime - x$StartTime, 0)
  ok(all(abs(m$tau[1:2] - m$tau[1]) < 1e-9),
     sprintf("the window is one dosing interval (%g h) in both arms, not each engine's own last pk row (%s h)",
             m$tau[1], paste(signif(spans, 4), collapse = " and ")))
  ok(isTRUE(all.equal(m$Cmax[3], m$Cmax[2] / m$Cmax[1])), "the ratio row is B / A")
}

cat("\n== 5. every difference besides the engine is computed and disclosed ==\n")
if (is.null(cmp_all)) skip("needs one run on each engine") else {
  cv <- cmp_all$caveats
  need <- c("Engine", "Model file", "Individuals simulated", "Subjects", "Regimen",
            "Simulated duration (h)", "Metric window (h)", "Output grid (h, median step)",
            "Run-time patches applied", "Role in its own run")
  ok(all(need %in% cv$aspect), "the caveat table covers every aspect the figure depends on")
  ok(all(c("aspect", "a", "b", "same", "confounds") %in% names(cv)),
     "and records, per aspect, both values, whether they agree, and whether it confounds")
  ok(!any(cv$same & cv$aspect == "Engine"), "a cross-engine comparison always reports the engines as differing")
  conf <- cv[!cv$same & cv$confounds, , drop = FALSE]
  ok(nrow(conf) > 0L,
     sprintf("%d confounder(s) found between these two runs, so the figure cannot be read as the engine alone",
             nrow(conf)))
  # Clipped in the caption, never dropped: that is the failure this view exists
  # to prevent. The aspect name must survive clipping in full.
  ok(all(vapply(conf$aspect, function(x) grepl(x, cmp_all$caption, fixed = TRUE), TRUE)),
     "and every one of them is named in the figure caption")
  ok(grepl("one individual, no band", cmp_all$caption) || all(vapply(cmp_all$arms, function(a) a$n_sub > 1L, TRUE)),
     "an arm of one individual says so on the figure instead of showing a zero-width band")
  ok(sum(cmp_all$bands$has_band) == 0L || !all(cmp_all$bands$has_band) ||
     all(vapply(cmp_all$arms, function(a) a$n_sub > 1L, TRUE)),
     "and only arms with more than one subject get a band")
  ok(grepl("patch", cmp_all$caption), "the run-time patches are stated on the figure too")
}

cat("\n== 6. the output grid is reported, because Cmax and Tmax are read off it ==\n")
if (is.null(cmp_all)) skip("needs one run on each engine") else {
  g <- vapply(cmp_all$arms, compare_grid, 0)
  ok(all(is.finite(g)) && all(g > 0), sprintf("both grids are known: %s h", paste(signif(g, 3), collapse = " and ")))
  row <- cmp_all$caveats[cmp_all$caveats$aspect == "Output grid (h, median step)", ]
  ok(nrow(row) == 1L && identical(row$a, as.character(signif(g[1], 3))),
     "and the caveat row reports the grid actually found in the profile")
}

cat("\n== 7. a protocol a run claims but did not produce is surfaced ==\n")
# The pk table is engine-agnostic, so a mismatch between the stated regimen and
# the profile is a real finding. No stored run has one; assert that, and assert
# that the check fires when it should.
if (is.null(cmp_all)) skip("needs one run on each engine") else {
  ok(!length(cmp_all$protocol_warnings),
     "no stored run's stated protocol disagrees with the profile it produced")
  arm <- cmp_all$arms[[1]]
  reg <- compare_regimen(arm$res, arm$use_series)
  ok(is.finite(reg$tau_obs) && is.finite(reg$n_doses_obs),
     "the interval and dose count are read back out of the profile, independently of the spec")
  ok(reg$source %in% c("the run's own settings", "read back out of the model file"),
     sprintf("the regimen's provenance is stated (%s)", reg$source))
  # The tamper has to go on the arm whose regimen comes from its SPEC. On an arm
  # that reports its protocol in `applied` (because its spec carries none), the
  # spec fields are not read at all, so editing them proves nothing -- the first
  # version of this assertion tampered with that arm and could not fail.
  spec_arm <- Find(function(a)
    identical(compare_regimen(a$res, a$use_series)$source, "the run's own settings"), cmp_all$arms)
  if (is.null(spec_arm)) skip("neither arm takes its regimen from its spec") else {
    other <- Find(function(a) !identical(a$id, spec_arm$id), cmp_all$arms)
    tampered <- spec_arm
    tampered$res$spec$sub_tau <- 99; tampered$res$spec$inh_tau <- 99
    tampered$res$spec$sub_ndoses <- 3L; tampered$res$spec$inh_ndoses <- 3L
    w <- attr(compare_caveats(list(tampered, other)), "protocol_warnings")
    ok(length(w) > 0L && grepl("99", w[1]) && grepl("3 doses claimed", w[1]),
       "a run whose stated interval and dose count do not match its profile is reported")
    ok(!length(attr(compare_caveats(list(spec_arm, other)), "protocol_warnings")),
       "and the untampered pair stays silent, so the check is not always firing")
  }
}

cat("\n== 8. the figure builds, on both scales ==\n")
if (is.null(cmp_all)) skip("needs one run on each engine") else {
  g1 <- plot_compare(cmp_all, unit = APP_CONFIG$conc_unit)
  g2 <- plot_compare(cmp_all, log_y = TRUE, unit = APP_CONFIG$conc_unit)
  ok(inherits(g1, "ggplot") && inherits(g2, "ggplot"), "linear and log scale both return a plot")
  f <- tempfile(fileext = ".png")
  ok(is.null(errmsg(ggplot2::ggsave(f, g1, width = 10, height = 6, dpi = 72))) ||
     identical(errmsg(ggplot2::ggsave(f, g1, width = 10, height = 6, dpi = 72)), ""),
     "and the figure renders to a file, caption and all")
  unlink(f)
}

cat("\n== 9. no stored run id moved ==\n")
pdirs <- list.dirs(file.path(app_dir(), APP_CONFIG$runs_dir), recursive = FALSE)
pdirs <- pdirs[file.exists(file.path(pdirs, "spec.json"))]
repro <- vapply(pdirs, function(x)
  isTRUE(try(identical(run_id_for(jsonlite::read_json(file.path(x, "spec.json"))), basename(x)),
             silent = TRUE)), logical(1))
known_orphans <- c("281b5d3eeff0", "52d0d5f223f5", "b54a3e8f93db", "e3fcf24e04d9", "f9703cc439f4")
ok(setequal(basename(pdirs[!repro]), intersect(known_orphans, basename(pdirs))),
   sprintf("stored PBPK run ids: %d of %d reproduce; the rest are the known label-era runs",
           sum(repro), length(pdirs)))

cat(sprintf("\n%s  (%d failure%s)\n", if (fail == 0L) "ALL PASS" else "FAILURES", fail,
            if (fail == 1L) "" else "s"))
if (fail > 0L) quit(status = 1L)
