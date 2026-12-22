# ---------------------------------------------------------------------------
# Cross-engine comparison (Phase G3).
#
# Two stored runs of the same compound overlaid, with everything that differs
# BESIDES the engine stated on the figure. The point of this file is the second
# half of that sentence: an overlay of two engines is only readable as "engine A
# vs engine B" if nothing else differs, and here plenty else does -- the PK-Sim
# ritonavir model is one European individual, our Simcyp runs are a Chinese
# healthy-volunteer population. So the caveats are COMPUTED from the two runs
# rather than written down, and they cannot go stale when the runs change.
#
# Nothing here is engine-specific. An arm is built from the stored contract
# (docs/pbpk_engine_contract.md section 3) plus the two protocol conventions in
# section 6, so a third engine needs no change to this file.
# ---------------------------------------------------------------------------

# Which molecule a series carries in a given run.
#
# This is the whole reason the comparison does not match on series name. The
# three series names are ROLES, not compounds: the stored Simcyp run of
# ritonavir alone is a `ritonavir` drug entry with no booster, so its ritonavir
# is `sub_inh`, while the PK-Sim ritonavir model maps the same molecule to
# `inh`. Matching on the role name says those two runs share nothing, which is
# false -- they are the same compound on the same regimen. So the molecule is
# resolved, and the difference in role becomes a stated caveat instead.
compare_compound <- function(res, series) {
  eng <- spec_engine(res$spec)
  if (!identical(eng, PBPK_DEFAULT_ENGINE)) {
    decl <- tryCatch(drug_pbpk_model(drug_get(spec_drug(res$spec)), res$spec$workspace, eng),
                     error = function(e) NULL)
    if (!is.null(decl) && length(decl$compounds)) {
      for (c0 in decl$compounds)
        if (identical(as.character(c0$series), series)) return(as.character(c0$name))
    }
  }
  d <- tryCatch(drug_get(spec_drug(res$spec)), error = function(e) NULL)
  if (is.null(d)) return(series)
  nm <- if (identical(series, "inh")) d$booster$name else d$antiviral$name
  if (is.null(nm) || !length(nm) || !nzchar(nm)) series else as.character(nm)
}

# series -> molecule, for every series a run carries.
compare_compound_map <- function(res) {
  s <- sort(unique(as.character(res$profiles$series)))
  stats::setNames(vapply(s, function(x) compare_compound(res, x), ""), s)
}

# The regimen an arm actually ran, in the order the contract allows it to be known:
#   1. the platform's own spec fields, for the reference engine;
#   2. the `applied` rows a non-reference worker reports its read-back protocol in
#      (dose_mg / tau_h / n_doses -- contract section 6);
#   3. not stated.
# tau and the dose count are then cross-checked against the pk table, which is
# engine-agnostic, and a disagreement becomes a caveat rather than being hidden.
compare_regimen <- function(res, series) {
  s <- res$spec
  key <- if (identical(series, "inh")) "inh" else "sub"
  num <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x)[1]
  dose <- num(s[[paste0(key, "_dose")]])
  tau <- num(s[[paste0(key, "_tau")]])
  nd <- num(s[[paste0(key, "_ndoses")]])
  src <- "the run's own settings"
  if (!is.finite(dose) && !is.null(res$applied)) {
    from_applied <- function(nm) {
      i <- which(res$applied$setting == nm)
      if (!length(i)) NA_real_ else suppressWarnings(as.numeric(res$applied$engine_value[i[1]]))
    }
    dose <- from_applied("dose_mg"); tau <- from_applied("tau_h"); nd <- from_applied("n_doses")
    src <- "read back out of the model file"
  }
  if (!is.finite(dose)) src <- "not stated"
  # what the profile itself says
  d <- tryCatch(dose_table(res), error = function(e) NULL)
  n_obs <- if (is.null(d)) NA_real_ else nrow(d)
  tau_obs <- if (is.null(d) || nrow(d) < 2) NA_real_ else stats::median(d$EndTime - d$StartTime)
  list(dose_mg = dose, tau_h = tau, n_doses = nd, source = src,
       n_doses_obs = n_obs, tau_obs = tau_obs,
       text = if (is.finite(dose)) sprintf("%g mg q%gh x%g", dose, tau, nd) else "not stated")
}

# Which individual or population an arm represents, in words. The reference
# engine names a population file; another engine states it in its declaration
# and the worker copies that into meta. Either way it is shown, never inferred.
compare_individuals <- function(res) {
  p <- res$meta$population
  if (!is.null(p) && length(p) == 1L && nzchar(p)) return(as.character(p))
  pf <- res$spec$population_file
  if (!is.null(pf) && length(pf) && nzchar(pf)) return(sub("\\.lbrz$", "", pf))
  "the individual(s) stored in the model file"
}

# One side of the comparison, read from storage only.
compare_arm <- function(id, cfg = APP_CONFIG) {
  f <- file.path(runs_root(cfg), id, "results.rds")
  if (!file.exists(f)) stop("No stored result for run ", id, ".")
  res <- readRDS(f)
  eng <- spec_engine(res$spec)
  patches <- if (is.null(res$applied) || !"patch_from" %in% names(res$applied)) NULL
             else res$applied[!is.na(res$applied$patch_from), , drop = FALSE]
  n_patch <- if (is.null(patches)) 0L else nrow(patches)
  n_live <- if (!n_patch) 0L else sum(patches$patch_from != patches$patch_to)
  list(id = id, name = pbpk_run_name(id, cfg),
       engine = eng, engine_label = pbpk_engine_label(eng),
       engine_short = tryCatch(pbpk_engine(eng)$short, error = function(e) eng),
       drug = drug_get(spec_drug(res$spec))$short,
       model = basename(res$spec$workspace %||% "(unknown)"),
       series = sort(unique(as.character(res$profiles$series))),
       compounds = compare_compound_map(res),
       n_sub = as.integer(res$meta$n_sub %||% length(unique(res$profiles$id))),
       duration_h = max(res$profiles$time),
       individuals = compare_individuals(res),
       patches = patches, n_patches = n_patch, n_patches_live = n_live,
       res = res)
}

# Molecules both arms carry. An overlay of two different molecules is not a
# comparison, so there is nothing to show unless this is non-empty.
# Ordered so the drug as actually given comes first: that is the molecule a user
# almost always means, and `intersect()`'s own order is an accident of storage.
compare_compounds_common <- function(arms) {
  common <- Reduce(intersect, lapply(arms, function(a) unname(a$compounds)))
  if (length(common) < 2L) return(common)
  pref <- unname(arms[[1]]$compounds[intersect(c("sub_inh", "sub_noinh", "inh"),
                                               names(arms[[1]]$compounds))])
  c(intersect(pref, common), setdiff(common, pref))
}

# The series an arm carries a given molecule in. A run that happens to carry it
# twice (with and without its booster) is matched on the inhibited arm, which is
# the drug as actually given.
compare_series_for <- function(arm, compound) {
  hits <- names(arm$compounds)[unname(arm$compounds) == compound]
  if (!length(hits)) return(NA_character_)
  for (pref in c("sub_inh", "inh", "sub_noinh")) if (pref %in% hits) return(pref)
  hits[1]
}

# Median trace plus spread, per arm, each from its own series. An arm of one
# individual gets no band: drawing a ribbon of zero width next to a real
# 5th-95th percentile band would read as "tight prediction" rather than "n = 1".
compare_bands <- function(arms) {
  parts <- lapply(arms, function(a) {
    q <- profile_quantiles(a$res$profiles, a$use_series)
    if (is.null(q)) return(NULL)
    q$arm <- a$label; q$n <- a$n_sub
    q$has_band <- a$n_sub > 1L
    q
  })
  parts <- parts[!vapply(parts, is.null, TRUE)]
  if (!length(parts)) return(NULL)
  do.call(rbind, parts)
}

# Exposure on the median trace, computed the same way for both arms so the two
# numbers are comparable. Deliberately NOT taken from each engine's own pk
# table: those are the engines' own Cmax/AUC definitions, and comparing them
# would fold a definitional difference into an engine difference.
# dose_table() keys off the run's own primary series; here each arm is read on
# the series carrying the compared molecule, which need not be that one.
compare_dose_table <- function(res, series) {
  pk <- res$pk
  d <- unique(pk[pk$series == series & pk$Dose > 0 & pk$Individual == 1,
                 c("Dose", "StartTime", "EndTime")])
  d[order(d$Dose), ]
}

# The interval the comparison metrics are read over: the LAST dosing interval,
# running one dosing interval from the last dose.
#
# Not the engines' own last pk row, which is where a first attempt at this went
# wrong. A Simcyp run's final "dose" row runs from the last dose to the end of
# the study, so its Cmin was a terminal washout concentration while PK-Sim's was
# a real trough -- a hundredfold ratio that was an artefact of two different
# interval definitions, not a difference between the engines. Taking one dosing
# interval from the last dose gives both arms the same window, and `tau` is
# reported so the window is visible rather than assumed.
compare_window <- function(res, series) {
  d <- tryCatch(compare_dose_table(res, series), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  starts <- sort(d$StartTime)
  t0 <- starts[length(starts)]
  tau <- if (length(starts) > 1) stats::median(diff(starts)) else NA_real_
  if (!is.finite(tau)) {
    # a single dose: run to the end of what was simulated
    t1 <- max(res$profiles$time)
  } else {
    t1 <- min(t0 + tau, max(res$profiles$time))
  }
  if (!is.finite(t0) || !is.finite(t1) || t1 <= t0) return(NULL)
  list(t0 = t0, t1 = t1)
}

compare_metrics <- function(arms, unit = "mg/L") {
  rows <- lapply(arms, function(a) {
    q <- profile_quantiles(a$res$profiles, a$use_series)
    if (is.null(q)) return(NULL)
    q <- q[order(q$time), ]
    w <- compare_window(a$res, a$use_series)
    if (is.null(w))
      return(data.frame(arm = a$label, n = a$n_sub, t0 = NA_real_, tau = NA_real_,
                        Cmax = NA_real_, Tmax = NA_real_, Cmin = NA_real_, AUCtau = NA_real_,
                        stringsAsFactors = FALSE))
    inw <- q$time >= w$t0 & q$time <= w$t1
    cmin <- conc_before(q$time, q$med, w$t1)
    auc <- if (sum(inw) < 2L) NA_real_ else {
      t <- q$time[inw]; c0 <- q$med[inw]
      sum(diff(t) * (utils::head(c0, -1) + utils::tail(c0, -1)) / 2)
    }
    i <- if (any(inw)) which(inw)[which.max(q$med[inw])] else NA_integer_
    data.frame(arm = a$label, n = a$n_sub, t0 = w$t0, tau = w$t1 - w$t0,
               Cmax = if (is.na(i)) NA_real_ else q$med[i],
               Tmax = if (is.na(i)) NA_real_ else q$time[i] - w$t0,
               Cmin = cmin, AUCtau = auc, stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, TRUE)]
  if (!length(rows)) return(NULL)
  m <- do.call(rbind, rows)
  if (nrow(m) == 2L) {
    ratio <- function(x) if (all(is.finite(x)) && x[1] != 0) x[2] / x[1] else NA_real_
    m <- rbind(m, data.frame(arm = "Ratio (B / A)", n = NA_integer_,
                             t0 = NA_real_, tau = NA_real_,
                             Cmax = ratio(m$Cmax), Tmax = ratio(m$Tmax),
                             Cmin = ratio(m$Cmin), AUCtau = ratio(m$AUCtau),
                             stringsAsFactors = FALSE))
  }
  attr(m, "unit") <- unit
  m
}

# Everything that differs between the two arms, computed. `same == FALSE` rows
# are the confounders: each one is a reason the overlay cannot be read as the
# engine alone. `confounds` marks the ones that change the predicted exposure
# as opposed to only the presentation.
compare_grid <- function(arm) {
  t <- sort(unique(arm$res$profiles$time[arm$res$profiles$series == arm$use_series]))
  if (length(t) < 2L) NA_real_ else stats::median(diff(t))
}

compare_window_text <- function(arm) {
  w <- compare_window(arm$res, arm$use_series)
  if (is.null(w)) "not determined" else sprintf("%g to %g", signif(w$t0, 6), signif(w$t1, 6))
}

compare_caveats <- function(arms) {
  a <- arms[[1]]; b <- arms[[2]]
  reg_a <- compare_regimen(a$res, a$use_series); reg_b <- compare_regimen(b$res, b$use_series)
  role <- c(sub_inh = "the drug as given", sub_noinh = "the drug without its booster",
            inh = "the booster")
  row <- function(aspect, va, vb, confounds = TRUE) {
    data.frame(aspect = aspect, a = as.character(va), b = as.character(vb),
               same = identical(as.character(va), as.character(vb)),
               confounds = confounds, stringsAsFactors = FALSE)
  }
  out <- rbind(
    row("Engine", a$engine_label, b$engine_label, confounds = FALSE),
    row("Model file", a$model, b$model),
    row("Drug entry it was run under", a$drug, b$drug, confounds = FALSE),
    # Same molecule, different role: the compared series is `inh` in one run and
    # `sub_inh` in the other. That is not an exposure confounder by itself, but
    # it has to be visible or the two curves look like different compounds.
    row("Role in its own run", role[[a$use_series]] %||% a$use_series,
        role[[b$use_series]] %||% b$use_series, confounds = FALSE),
    row("Individuals simulated", a$individuals, b$individuals),
    row("Subjects", a$n_sub, b$n_sub),
    row("Regimen", reg_a$text, reg_b$text),
    row("Regimen known from", reg_a$source, reg_b$source, confounds = FALSE),
    # The two runs may stop at different times. That changes where the curves
    # end, but not the metrics, which are read over the last dosing interval in
    # each arm -- so it is shown and not called a confounder.
    row("Simulated duration (h)", signif(a$duration_h, 6), signif(b$duration_h, 6),
        confounds = FALSE),
    row("Metric window (h)", compare_window_text(a), compare_window_text(b)),
    # Cmax and Tmax are read off a grid, so a coarser grid both misses the peak
    # and quantises Tmax. Simcyp writes roughly every 0.65 h; a PK-Sim model
    # carries its own output schema. Worth stating next to a Tmax difference.
    row("Output grid (h, median step)", signif(compare_grid(a), 3), signif(compare_grid(b), 3)),
    row("Run-time patches applied", sprintf("%d (%d change a value)", a$n_patches, a$n_patches_live),
        sprintf("%d (%d change a value)", b$n_patches, b$n_patches_live))
  )
  # The pk table is engine-agnostic, so a protocol that disagrees with what the
  # run claims is a real finding, not a presentation detail.
  chk <- function(arm, reg) {
    bad <- character()
    if (is.finite(reg$tau_h) && is.finite(reg$tau_obs) &&
        abs(reg$tau_h - reg$tau_obs) > 1e-6)
      bad <- c(bad, sprintf("interval %g h claimed, %g h in the profile", reg$tau_h, reg$tau_obs))
    if (is.finite(reg$n_doses) && is.finite(reg$n_doses_obs) && reg$n_doses != reg$n_doses_obs)
      bad <- c(bad, sprintf("%g doses claimed, %g in the profile", reg$n_doses, reg$n_doses_obs))
    if (!length(bad)) NULL else paste0(arm$name, ": ", paste(bad, collapse = "; "))
  }
  attr(out, "protocol_warnings") <- c(chk(a, reg_a), chk(b, reg_b))
  out
}

# A caption that states the comparison's limits on the figure itself, built from
# the caveats so it cannot drift from them.
compare_caption <- function(arms, cav) {
  bits <- vapply(arms, function(a)
    if (a$n_sub > 1L) sprintf("%s: median of %d, band 5th-95th percentile", a$label, a$n_sub)
    else sprintf("%s: one individual, no band", a$label), "")
  conf <- cav[!cav$same & cav$confounds, , drop = FALSE]
  txt <- paste(bits, collapse = " · ")
  # The caveat table carries the full values; on the figure they are clipped so
  # the caption stays readable. Clipped, never dropped: a confounder left off
  # the figure is the failure this whole view exists to prevent.
  clip <- function(x, n = 42) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
  if (nrow(conf))
    txt <- paste0(txt, "\nAlso differs, so this is not an engine-only comparison: ",
                  paste(sprintf("%s (%s vs %s)", conf$aspect, clip(conf$a), clip(conf$b)),
                        collapse = "; "), ".")
  live <- vapply(arms, function(a) a$n_patches_live, 0L)
  if (any(live > 0L))
    txt <- paste0(txt, "\nRun-time patches that changed a value: ",
                  paste(sprintf("%s %d", vapply(arms, function(a) a$label, ""), live),
                        collapse = ", "), ". See the Runs page for each one.")
  else if (any(vapply(arms, function(a) a$n_patches, 0L) > 0L))
    txt <- paste0(txt, "\nDeclared run-time patches are all no-ops on these models; ",
                  "each is listed with its before and after value on the Runs page.")
  txt
}

COMPARE_ARM_COLOURS <- c("#4f9cd8", "#e0953f")

# A ggplot caption does not wrap, so a long one is silently cut off at the plot
# edge -- which on this figure would mean losing a confounder. Wrap it here.
compare_wrap <- function(txt, width = 118) {
  paste(unlist(lapply(strsplit(txt, "\n", fixed = TRUE)[[1]],
                      function(l) strwrap(l, width = width))), collapse = "\n")
}

plot_compare <- function(cmp, log_y = FALSE, unit = "mg/L", xlim = NULL) {
  b <- cmp$bands
  if (is.null(b) || !nrow(b)) return(NULL)
  arm_names <- vapply(cmp$arms, function(a) a$label, "")
  cols <- stats::setNames(COMPARE_ARM_COLOURS[seq_along(arm_names)], arm_names)
  b$arm <- factor(b$arm, levels = arm_names)
  g <- ggplot2::ggplot(b, ggplot2::aes(time, med, colour = arm, fill = arm))
  if (any(b$has_band))
    g <- g + ggplot2::geom_ribbon(data = b[b$has_band, ],
                                  ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA)
  g <- g + ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    # The ribbon's fill repeats what the line colour already says, and only one
    # arm may have a band -- a second legend would read as a third series.
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::labs(x = "Time (h)", y = paste0("Plasma concentration (", unit, ")"),
                  caption = compare_wrap(cmp$caption)) +
    theme_studio()
  if (log_y) g <- g + ggplot2::scale_y_log10()
  if (!is.null(xlim)) g <- g + ggplot2::coord_cartesian(xlim = xlim)
  g
}

# The whole comparison. `compound` must be carried by both arms; each arm is
# then read on whichever of its own series carries it.
compare_build <- function(id_a, id_b, compound = NULL, cfg = APP_CONFIG) {
  if (identical(id_a, id_b)) stop("Pick two different runs to compare.")
  arms <- list(compare_arm(id_a, cfg), compare_arm(id_b, cfg))
  common <- compare_compounds_common(arms)
  if (!length(common))
    stop("These two runs have no molecule in common: ", arms[[1]]$name, " carries ",
         paste(unique(unname(arms[[1]]$compounds)), collapse = "/"), " and ", arms[[2]]$name,
         " carries ", paste(unique(unname(arms[[2]]$compounds)), collapse = "/"),
         ". There is nothing to overlay; a comparison needs the same molecule on both sides.")
  if (is.null(compound) || !compound %in% common) compound <- common[1]
  for (i in seq_along(arms)) arms[[i]]$use_series <- compare_series_for(arms[[i]], compound)
  arms[[1]]$label <- paste0("A · ", arms[[1]]$engine_short)
  arms[[2]]$label <- paste0("B · ", arms[[2]]$engine_short)
  if (identical(arms[[1]]$label, arms[[2]]$label)) {
    arms[[1]]$label <- paste0("A · ", arms[[1]]$engine_short, " (", arms[[1]]$model, ")")
    arms[[2]]$label <- paste0("B · ", arms[[2]]$engine_short, " (", arms[[2]]$model, ")")
  }
  cav <- compare_caveats(arms)
  cmp <- list(arms = arms, compound = compound, common = common,
              bands = compare_bands(arms),
              metrics = compare_metrics(arms, cfg$conc_unit %||% "mg/L"),
              caveats = cav,
              protocol_warnings = attr(cav, "protocol_warnings"))
  cmp$caption <- compare_caption(arms, cav)
  cmp
}
