# ---------------------------------------------------------------------------
# Plots and tables for the PBPK-PD-VD outcome pages (studio style).
# ---------------------------------------------------------------------------

VD_AGE_BREAKS <- c(-Inf, 30, 41, 52, 63, 74, 85, Inf)
VD_AGE_LABELS <- c("≤30", "31–41", "42–52", "53–63", "64–74", "75–85", "85+")

vd_age_band <- function(age) cut(age, VD_AGE_BREAKS, VD_AGE_LABELS, right = TRUE)

# ---- viral load bands -------------------------------------------------------------
plot_vd_bands <- function(res, show_traj = FALSE, lod = VD_SPEC$lod) {
  b <- res$bands
  b[, -1] <- lapply(b[, -1], function(x) pmax(x, lod))
  s <- res$subjects
  trt <- c(stats::median(s$t_trt), stats::median(s$t_stop))
  onset <- stats::median(s$incub)
  ymax <- max(b$q95, na.rm = TRUE) + 0.5
  g <- ggplot2::ggplot(b, ggplot2::aes(time)) +
    ggplot2::annotate("rect", xmin = trt[1], xmax = trt[2], ymin = -Inf, ymax = Inf,
                      fill = STUDIO$blue, alpha = 0.07) +
    ggplot2::annotate("text", x = mean(trt), y = ymax, label = "treatment (median)", colour = STUDIO$blue,
                      size = 3.3, vjust = 1) +
    ggplot2::geom_vline(xintercept = onset, linetype = "dashed", colour = STUDIO$muted, linewidth = 0.4) +
    ggplot2::annotate("text", x = onset, y = ymax, label = "symptom onset", colour = STUDIO$muted,
                      size = 3.2, hjust = 1.05, vjust = 1)
  if (show_traj && !is.null(res$traj)) {
    tr <- res$traj; tr$VLog <- pmax(tr$VLog, lod)
    g <- g + ggplot2::geom_line(data = tr, ggplot2::aes(time, VLog, group = id), colour = "grey50",
                                alpha = 0.18, linewidth = 0.3)
  }
  g + ggplot2::geom_ribbon(ggplot2::aes(ymin = q05, ymax = q95), fill = STUDIO$blue, alpha = 0.12) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), fill = STUDIO$blue, alpha = 0.22) +
    ggplot2::geom_line(ggplot2::aes(y = q50), colour = STUDIO$blue, linewidth = 1) +
    ggplot2::geom_hline(yintercept = lod, linetype = "dotted", colour = STUDIO$warn, linewidth = 0.6) +
    ggplot2::annotate("text", x = Inf, y = lod, label = sprintf("LOD %.2f", lod), hjust = 1.05, vjust = -0.5,
                      colour = STUDIO$warn, size = 3.3) +
    ggplot2::scale_x_continuous(breaks = seq(0, 22, 2)) +
    ggplot2::coord_cartesian(ylim = c(lod - 0.3, ymax)) +
    ggplot2::labs(x = "Days since infection", y = "Viral load (log10 copies/mL)") +
    theme_studio()
}

# ---- rebound magnitude ---------------------------------------------------------------
plot_vd_dV <- function(sub, thr = VD_SPEC$rebound_threshold) {
  d <- sub[is.finite(sub$dV), ]
  d$Outcome <- factor(ifelse(d$dV >= thr, "Rebound", "No rebound"), c("No rebound", "Rebound"))
  ggplot2::ggplot(d, ggplot2::aes(dV, fill = Outcome)) +
    ggplot2::geom_histogram(binwidth = 0.2, boundary = 0, colour = NA, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = thr, linetype = "dashed", colour = STUDIO$warn, linewidth = 0.6) +
    ggplot2::annotate("text", x = thr, y = Inf, label = sprintf("rebound threshold %.1f log10", thr),
                      hjust = -0.05, vjust = 1.5, colour = STUDIO$warn, size = 3.3) +
    ggplot2::scale_fill_manual(values = c(`No rebound` = STUDIO$grey, Rebound = STUDIO$blue), name = NULL) +
    ggplot2::labs(x = "Rebound magnitude ΔV (log10 copies/mL)", y = "Virtual patients") +
    theme_studio()
}

wilson_ci <- function(x, n, z = 1.96) {
  p <- x / n; den <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den)
}

vd_rebound_by_group <- function(sub) {
  if (!all(c("Age", "Sex") %in% names(sub))) return(NULL)
  sub$AgeBand <- vd_age_band(sub$Age)
  sp <- split(sub, list(sub$AgeBand, sub$Sex), drop = TRUE)
  do.call(rbind, lapply(sp, function(d) {
    k <- sum(d$rebound, na.rm = TRUE); n <- nrow(d); ci <- wilson_ci(k, n)
    data.frame(AgeBand = d$AgeBand[1], Sex = d$Sex[1], n = n, pct = 100 * k / n,
               lo = 100 * ci[1], hi = 100 * ci[2])
  }))
}

plot_vd_rebound_groups <- function(sub) {
  d <- vd_rebound_by_group(sub)
  if (is.null(d)) return(NULL)
  d$Sex <- ifelse(d$Sex == "F", "Female", ifelse(d$Sex == "M", "Male", d$Sex))
  ggplot2::ggplot(d, ggplot2::aes(AgeBand, pct, fill = Sex)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.8), width = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), position = ggplot2::position_dodge(0.8),
                           width = 0.2, colour = STUDIO$muted) +
    ggplot2::geom_text(ggplot2::aes(label = paste0("n=", n), y = hi + 2), position = ggplot2::position_dodge(0.8),
                       size = 2.8, colour = STUDIO$muted) +
    ggplot2::scale_fill_manual(values = c(Female = STUDIO$purple, Male = STUDIO$blue), name = NULL) +
    ggplot2::labs(x = "Age band (years)", y = "Rebound probability (%)") +
    theme_studio()
}

# ---- drug exposure ------------------------------------------------------------------------
plot_vd_exposure <- function(pk, unit_label = "nM", drug = NULL, pd_set = NULL) {
  if (is.null(drug)) drug <- drug_get(DEFAULT_DRUG)
  # pd_set: id of the PD set in use; NULL = the drug's default. An effect-anchored set
  # has no IC50, so ic50_vivo is NA and the in vivo IC50 line is simply not drawn.
  pdv <- drug_pd(drug, pd_set)
  p <- do.call(rbind, lapply(names(pk$profiles), function(i) cbind(id = i, pk$profiles[[i]])))
  q <- stats::aggregate(C_nM ~ t_day, p, function(x) stats::quantile(x, c(.05, .5, .95)))
  q <- data.frame(t = q$t_day, lo = q$C_nM[, 1], med = q$C_nM[, 2], hi = q$C_nM[, 3])
  ic50_vivo <- pdv$prf * pdv$IC50
  ec90 <- if (is.null(drug$efficacy_reference$value_nM)) NA else as.numeric(drug$efficacy_reference$value_nM)
  ref_lab <- drug$efficacy_reference$label %||% "reference"
  g <- ggplot2::ggplot(q, ggplot2::aes(t)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(lo, 1), ymax = hi), fill = STUDIO$blue, alpha = 0.15) +
    ggplot2::geom_line(ggplot2::aes(y = pmax(med, 1)), colour = STUDIO$blue, linewidth = 1)
  if (is.finite(ic50_vivo)) g <- g +
    ggplot2::geom_hline(yintercept = ic50_vivo, linetype = "dashed", colour = STUDIO$purple, linewidth = 0.6) +
    ggplot2::annotate("text", x = Inf, y = ic50_vivo, hjust = 1.02, vjust = -0.5, size = 3.3, colour = STUDIO$purple,
                      label = sprintf("in vivo IC50 = prf × IC50 = %s nM", format(round(ic50_vivo), big.mark = ",")))
  if (is.finite(ec90)) g <- g +
    ggplot2::geom_hline(yintercept = ec90, linetype = "dashed", colour = STUDIO$warn, linewidth = 0.6) +
    ggplot2::annotate("text", x = Inf, y = ec90, hjust = 1.02, vjust = -0.5, size = 3.3, colour = STUDIO$warn,
                      label = sprintf("%s %s nM", ref_lab, format(ec90, big.mark = ",")))
  g + ggplot2::scale_y_log10(labels = function(x) format(x, big.mark = ",", scientific = FALSE)) +
    ggplot2::labs(x = "Days since first dose", y = paste0(drug$antiviral$name, " plasma concentration (", unit_label, ")")) +
    theme_studio()
}
