# ---------------------------------------------------------------------------
# Summaries and plots computed from a results object (see sim_worker.R).
# ---------------------------------------------------------------------------

geomean <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) return(NA_real_)
  exp(mean(log(x)))
}

profile_quantiles <- function(profiles, series, probs = c(0.05, 0.5, 0.95)) {
  p <- profiles[profiles$series %in% series, ]
  if (!nrow(p)) return(NULL)
  q <- stats::aggregate(conc ~ series + time, data = p, FUN = function(x) stats::quantile(x, probs, na.rm = TRUE))
  data.frame(series = q$series, time = q$time,
             lo = q$conc[, 1], med = q$conc[, 2], hi = q$conc[, 3])
}

# Which series defines the dose grid. Normally the antiviral ("sub_inh"), which
# every Simcyp run has. A PK-Sim run of a booster-only model contributes "inh"
# alone, so fall back to whatever the run does carry rather than returning an
# empty dose list and emptying the dose selectors.
pk_dose_series <- function(res) {
  s <- unique(res$pk$series)
  if ("sub_inh" %in% s) "sub_inh" else if (length(s)) s[1] else "sub_inh"
}

# Dose times for the substrate (start of each dosing interval).
dose_table <- function(res) {
  pk <- res$pk
  d <- unique(pk[pk$series == pk_dose_series(res) & pk$Dose > 0 & pk$Individual == 1,
                 c("Dose", "StartTime", "EndTime")])
  d[order(d$Dose), ]
}

# Concentration at the last output time point at or before t. Interpolating
# would cross the next dose, because the output grid (~0.65 h) is coarser
# than the dosing times and the point after t already includes absorption.
conc_before <- function(time, conc, t) {
  i <- findInterval(t + 1e-8, time)
  if (i < 1) NA_real_ else conc[i]
}

# Per-individual, per-dose PK: Simcyp Cmax/AUC plus Ctrough read from the
# profile just before the end of the dosing interval (start + tau).
pk_individual <- function(res, tau_sub, tau_inh, labels = COMPOUND_LABELS) {
  pk <- res$pk[res$pk$Dose > 0, ]
  pk$tau <- ifelse(pk$series == "inh", tau_inh, tau_sub)
  pk$Ctrough <- NA_real_
  for (s in unique(pk$series)) {
    p <- res$profiles[res$profiles$series == s, ]
    if (!nrow(p)) next
    sp <- split(p, p$id)
    idx <- which(pk$series == s)
    pk$Ctrough[idx] <- mapply(function(id, t) {
      d <- sp[[as.character(id)]]
      if (is.null(d)) return(NA_real_)
      conc_before(d$time, d$conc, t)
    }, pk$Individual[idx], pk$StartTime[idx] + pk$tau[idx])
  }
  pk$label <- labels[pk$series]
  pk
}

pk_summary <- function(pk_ind, doses, unit, ec90 = NA) {
  d <- pk_ind[pk_ind$Dose %in% doses, ]
  if (!nrow(d)) return(NULL)
  grp <- split(d, list(d$label, d$Dose), drop = TRUE)
  rows <- lapply(grp, function(g) {
    q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
    fmt <- function(x) sprintf("%.3g (%.3g–%.3g)", geomean(x), q(x, 0.05), q(x, 0.95))
    out <- data.frame(
      Compound = g$label[1],
      Dose = g$Dose[1],
      N = nrow(g),
      Cmax = fmt(g$Cmax),
      Ctrough = fmt(g$Ctrough),
      AUC_interval = fmt(g$AUC),
      Tmax_median = sprintf("%.2f", stats::median(g$Tmax, na.rm = TRUE)),
      check.names = FALSE
    )
    out$`% Ctrough >= EC90` <- if (!is.na(ec90) && g$series[1] != "inh")
      sprintf("%.1f", 100 * mean(g$Ctrough >= ec90, na.rm = TRUE)) else ""
    out
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$Compound, out$Dose), ]
  names(out)[names(out) == "Cmax"] <- paste0("Cmax, ", unit)
  names(out)[names(out) == "Ctrough"] <- paste0("Ctrough, ", unit)
  names(out)[names(out) == "AUC_interval"] <- paste0("AUC interval, ", unit, "·h")
  names(out)[names(out) == "Tmax_median"] <- "Tmax (h, median)"
  rownames(out) <- NULL
  out
}

read_observed <- function(path) {
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  names(d) <- tolower(trimws(names(d)))
  if (!all(c("time", "conc") %in% names(d)))
    stop("Observed CSV needs at least columns 'Time' (h) and 'Conc'.")
  d$time <- as.numeric(d$time)
  d$conc <- as.numeric(d$conc)
  if (!"compound" %in% names(d)) d$compound <- "NMV"
  d$compound <- toupper(trimws(d$compound))
  d$series <- ifelse(d$compound %in% c("RTV", "RITONAVIR"), "inh", "sub_inh")
  if (!"sd" %in% names(d)) d$sd <- NA_real_
  if (!"study" %in% names(d)) d$study <- "Observed"
  d[is.finite(d$time) & is.finite(d$conc), ]
}

# Studio palette (same tokens as the CDSS app: www/cdss.css)
STUDIO <- list(blue = "#008BFF", grey = "#9AA5B1", purple = "#B07AA1", warn = "#E6A451",
               muted = "#69788a", grid = "#96A0AA33")
SERIES_COLOURS <- c(sub_inh = STUDIO$blue, sub_noinh = STUDIO$grey, inh = STUDIO$purple)

# Transparent, muted ggplot theme so figures sit on the studio cards in light and dark mode.
# Mid-grey text that keeps contrast on both the dark and the light card background.
STUDIO$text <- "#8b97a6"
STUDIO$text_strong <- "#9fabb9"

theme_studio <- function(base_size = 13.5) {
  ggplot2::theme_minimal(base_size = base_size, base_family = "Segoe UI") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = STUDIO$text),
      axis.text = ggplot2::element_text(colour = STUDIO$text, size = base_size * 0.85),
      axis.title = ggplot2::element_text(colour = STUDIO$text_strong, size = base_size * 0.95, face = "bold"),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      axis.line = ggplot2::element_line(colour = "#96A0AA66", linewidth = 0.5),
      axis.ticks = ggplot2::element_line(colour = "#96A0AA66", linewidth = 0.4),
      legend.text = ggplot2::element_text(colour = STUDIO$text_strong, size = base_size * 0.85),
      plot.margin = ggplot2::margin(8, 14, 6, 6),
      panel.grid.major = ggplot2::element_line(colour = STUDIO$grid, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      panel.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.key = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.position = "top", legend.justification = "left",
      plot.caption = ggplot2::element_text(colour = STUDIO$muted, size = base_size * 0.8, hjust = 0)
    )
}

plot_profiles <- function(res, series, log_y = FALSE, show_ind = FALSE, ec90 = NA,
                          obs = NULL, unit = "mg/L", xlim = NULL, labels = COMPOUND_LABELS, ref_label = "EC90") {
  q <- profile_quantiles(res$profiles, series)
  if (is.null(q)) return(NULL)
  q$label <- labels[q$series]
  cols <- stats::setNames(SERIES_COLOURS[series], labels[series])
  g <- ggplot2::ggplot(q, ggplot2::aes(time, med, colour = label, fill = label))
  if (show_ind) {
    ids <- unique(res$profiles$id)
    ids <- ids[seq_len(min(50, length(ids)))]
    ind <- res$profiles[res$profiles$series %in% series & res$profiles$id %in% ids, ]
    ind$label <- labels[ind$series]
    g <- g + ggplot2::geom_line(data = ind, ggplot2::aes(time, conc, group = interaction(id, label)),
                                alpha = 0.15, linewidth = 0.3, inherit.aes = FALSE,
                                colour = "grey40")
  }
  g <- g +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "Time (h)", y = paste0("Plasma concentration (", unit, ")")) +
    theme_studio()
  if (!is.na(ec90) && any(series %in% c("sub_inh", "sub_noinh"))) {
    g <- g + ggplot2::geom_hline(yintercept = ec90, linetype = "dashed", colour = STUDIO$warn, linewidth = 0.7) +
      ggplot2::annotate("text", x = Inf, y = ec90, label = paste(ref_label, signif(ec90, 3), unit), hjust = 1.05, vjust = -0.6,
                        colour = STUDIO$warn, size = 3.4)
  }
  if (!is.null(obs) && nrow(obs)) {
    o <- obs[obs$series %in% series, ]
    if (nrow(o)) {
      g <- g + ggplot2::geom_point(data = o, ggplot2::aes(time, conc, shape = study),
                                   inherit.aes = FALSE, size = 2.2, colour = STUDIO$muted) +
        ggplot2::scale_shape_discrete(name = NULL)
      if (any(is.finite(o$sd))) {
        g <- g + ggplot2::geom_errorbar(data = o[is.finite(o$sd), ],
                                        ggplot2::aes(time, ymin = pmax(conc - sd, 1e-6), ymax = conc + sd),
                                        inherit.aes = FALSE, width = 0.5, colour = STUDIO$muted)
      }
    }
  }
  if (log_y) g <- g + ggplot2::scale_y_log10()
  if (!is.null(xlim)) g <- g + ggplot2::coord_cartesian(xlim = xlim)
  g
}

COVARIATE_LABELS <- c(GFR = "GFR (mL/min)", Age = "Age (years)", BW = "Body weight (kg)",
                      HT = "Height (cm)", Sex = "Sex", SerumCreatinine = "Serum creatinine (µmol/L)")

# `series` defaults to the antiviral, which is what every Simcyp run carries and
# what this plot has always read. A run that carries only the booster (a PK-Sim
# model of one) would otherwise merge zero rows and draw an empty panel -- which
# only became visible once such a run had a population to plot against. The
# caller also has to drop the efficacy reference for a non-antiviral series: an
# EC90 line across a booster trough is a comparison with the wrong compound.
plot_ctrough_covariate <- function(pk_ind, demo, dose, covariate, ec90 = NA, unit = "mg/L",
                                   drug_name = "Nirmatrelvir", series = "sub_inh") {
  d <- pk_ind[pk_ind$series == series & pk_ind$Dose == dose, c("Individual", "Ctrough")]
  d <- merge(d, demo, by.x = "Individual", by.y = "id")
  if (!covariate %in% names(d) || !nrow(d)) return(NULL)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data[[covariate]], Ctrough)) +
    ggplot2::geom_point(alpha = 0.6, colour = SERIES_COLOURS[[series]] %||% SERIES_COLOURS[["sub_inh"]]) +
    ggplot2::labs(x = COVARIATE_LABELS[[covariate]] %||% covariate,
                  y = paste0(drug_name, " Ctrough, dose ", dose, " (", unit, ")")) +
    theme_studio()
  if (is.numeric(d[[covariate]]) && nrow(d) > 5)
    g <- g + ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = STUDIO$muted, linewidth = 0.7)
  if (!is.na(ec90)) g <- g + ggplot2::geom_hline(yintercept = ec90, linetype = "dashed", colour = STUDIO$warn, linewidth = 0.7)
  g
}
