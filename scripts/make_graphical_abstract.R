## Cover / graphical abstract for the PBPK-PD-VD platform paper -- OPTION K.
##
## Option J, rebalanced. Same content, same stored runs, same numbers.
##
##   top     The integrated PBPK-PD-viral-dynamics framework.
##   middle  The platform: identity and navigation, the declared scenario,
##           and the four outcome values it reports.
##   bottom  Three model outputs, drawn from the stored runs.
##
## No panel letters: a cover abstract is never cited and carries no caption,
## so letters would label nothing and break one continuous figure into pieces.
##
## WHAT CHANGED FROM OPTION J
##
##  * Proportion. In J the framework filled the full 172.8 mm measure and the
##    three plots were squeezed into 21 mm of height at the foot. The weight
##    was in the wrong place: the schematic is context, the plots are the
##    result. The workflow block is now inset to a 156 mm measure and its
##    boxes are shorter (chain 28 -> 26 mm, system 33 -> 29 mm, data band
##    22 -> 19 mm), while the plot row keeps the full measure and grows from
##    21 to 31 mm -- close to half again as tall.
##  * Symmetry. J's system row started at x = 10 while everything else
##    started at x = 4, and its two boxes used a gap unrelated to the chain's.
##    Every block now sits on the same frame: left edge WX, right edge
##    WX + WW, and one shared GAP between boxes in a row. The outer margins
##    are equal, so the workflow block is centred on the page rather than
##    merely left-aligned.
##  * Colour. J used five unrelated hues (blue, orange, purple, green, grey).
##    The three chain layers now run through one cool progression --
##    blue, teal, indigo -- which reads as a sequence because it is one;
##    the data band keeps a single warm green as the one contrasting
##    element, and the outcomes box is a neutral slate. The plot colours are
##    drawn from the same set, so a curve and the box it came from match.
##
## Sources, all read-only. The four group runs share day 3, 5 days,
## n = 1,000, seed 2025, pd_set default and model ng_reference; they differ
## in host and in the PBPK profile each group declares:
##   runs/68cb815139a5          PBPK, 300 mg BID, Sim-Chinese HV, 10 subjects
##   runs_vd/c3c8bc700689       healthy adults
##   runs_vd/3d0c5f1da7e2       older adults
##   runs_vd/65c6286bf7e3       diabetes
##   runs_vd/2e7cc9b36de3       comorbidity
##
## Format: 180 mm wide (Nature Portfolio double-column), 600 dpi, the plot
## window in millimetres so every coordinate is a real printed length;
## 7 pt box titles, 6.5 pt equations and plot titles, 6 pt labels and axis
## titles, 5.5 pt tick labels. Sentence case, no title block.
##
## Writes PNG (600 dpi) and PDF.

suppressPackageStartupMessages({library(ragg); library(png)})

## Run this from the repository root:  source("scripts/make_graphical_abstract.R")
## Override with the PBPKVD_ROOT environment variable if you run it elsewhere.
ROOT <- Sys.getenv("PBPKVD_ROOT", unset = getwd())
if (!dir.exists(file.path(ROOT, "runs_vd"))) {
  stop("ROOT does not look like the repository root (no runs_vd/ under '", ROOT,
       "'). setwd() to the repository root, or set PBPKVD_ROOT.", call. = FALSE)
}
OUT  <- file.path(ROOT, "docs/figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MM   <- 1 / 25.4
W_MM <- 180
H_MM <- 196
RES  <- 600
LOD  <- 1.26

asp <- function(x) dim(x)[2] / dim(x)[1]

## The three platform strips, captured from the running app at a device
## scale factor of 3 and cut on the application's own card borders.
## Produced by scripts/recapture_platform_strips.ps1.
FIG5   <- file.path(ROOT, "docs/figures/platform_strips")
S_HEAD <- readPNG(file.path(FIG5, "strip_head.png"))
S_BANN <- readPNG(file.path(FIG5, "strip_banner.png"))
S_TILE <- readPNG(file.path(FIG5, "strip_tiles.png"))

## ---- data for the three plots -------------------------------------------
pk  <- readRDS(file.path(ROOT, "runs/68cb815139a5/results.rds"))$profiles

pk_band <- function(ser) {
  d <- pk[pk$series == ser, ]
  tt <- sort(unique(d$time))
  q <- t(vapply(tt, function(u) {
    v <- d$conc[d$time == u]
    c(stats::quantile(v, .05, names = FALSE),
      stats::median(v),
      stats::quantile(v, .95, names = FALSE))
  }, numeric(3)))
  data.frame(time = tt, lo = q[, 1], mid = q[, 2], hi = q[, 3])
}
PK_NIR <- pk_band("sub_inh")     # nirmatrelvir, given with ritonavir
PK_RIT <- pk_band("inh")         # ritonavir

vd  <- readRDS(file.path(ROOT, "runs_vd/c3c8bc700689/results.rds"))
bd  <- vd$bands
for (q in c("q05", "q25", "q50", "q75", "q95")) bd[[q]] <- pmax(bd[[q]], LOD)
sb  <- vd$subjects
T_ONS  <- stats::median(sb$incub)
T_TRT  <- stats::median(sb$t_trt)
T_STOP <- stats::median(sb$t_stop)

GRP_RUNS <- c("c3c8bc700689", "3d0c5f1da7e2", "65c6286bf7e3", "2e7cc9b36de3")
GRP_NAME <- c("Healthy", "Older", "Diabetes", "Comorbidity")
GRP_MED  <- lapply(GRP_RUNS, function(i) {
  b <- readRDS(file.path(ROOT, "runs_vd", i, "results.rds"))$bands
  data.frame(time = b$time, v = pmax(b$q50, LOD))
})

## ---- type ---------------------------------------------------------------
pt <- function(p) p / 12
P_TITLE <- pt(7)
P_EQ    <- pt(6.5)
P_PANEL <- pt(6.5)
P_BODY  <- pt(6)
P_SMALL <- pt(5.5)

## ---- palette V -----------------------------------------------------------
## Azure / orange / sky / green. Three things are tuned separately:
##
##  * Borders carry the bright hue.
##  * Fills are tinted by DIFFERENT amounts per box. At one shared tint the
##    PBPK and viral-dynamics fills came out 7.8 dE apart -- the same pale
##    blue -- so the boxes separate by lightness as well as hue.
##  * Titles are darkened versions of the hue. The bright colours all failed
##    contrast against their own fill (the sky blue worst, at 1.74); these
##    sit between 4.4 and 5.6, which holds at 7 pt.
##
## The earlier blue/teal/indigo set was replaced because PBPK blue and
## viral-dynamics indigo collapsed to 7.4 dE under deuteranopia -- the same
## colour for roughly 6% of men. This set's worst case is 36.7.
## Tints: 0.70 / 0.80 / 0.80 / 0.78. The first pass pushed viral dynamics to
## 0.88 to pull it off PBPK blue, which left it reading as a white box beside
## two coloured ones. Deepening PBPK instead separates the pair (14.8 dE, and
## 15.4 under deuteranopia) while every box keeps visible colour.
C <- list(pb  = "#B9D1EC", pbB  = "#1565C0", pbT  = "#11539D",  # azure
          pd  = "#FCE8CC", pdB  = "#F08C00", pdT  = "#955700",  # orange
          vd  = "#DCF3FD", vdB  = "#4FC3F7", vdT  = "#2B6985",  # sky
          dat = "#D0EBDB", datB = "#2BA55B", datT = "#207A43",  # green
          out = "#F5F7F9", outB = "#5A6472")                    # slate
GREY <- "grey25"

BLUE  <- "#1565C0"; BLUE_L <- "#DCEAF8"; BLUE_M <- "#9CC4E6"
ORNG  <- "#F08C00"; ORNG_L <- "#FCE6C9"
GOLD  <- "#C07A2B"
## Curve colours. Healthy and Older are one hue at two lightnesses rather
## than two hues, because blue against sky-blue is exactly the pair that
## red-green deficiency collapses; lightness survives it.
GRP_COL <- c("#0D4F9E", "#4FA8DC", "#2BA55B", "#F08C00")
## Darker twins for text. A curve can be bright because it is a 1 mm-wide
## stroke on white; 5.5 pt type in the same colour is not readable there.
GRP_TXT <- c("#0D4F9E", "#2E7CAA", "#207A43", "#955700")
ORNG_T  <- "#955700"

bx <- function(x, y, w, h, fill, bd, lwd = 0.7)
  rect(x, y, x + w, y + h, col = fill, border = bd, lwd = lwd)
tx <- function(x, y, s, cex = P_BODY, font = 1, col = GREY, adj = c(.5, .5))
  text(x, y, s, cex = cex, font = font, col = col, adj = adj)
ar <- function(x0, y0, x1, y1, col = "grey45", lwd = 0.8)
  arrows(x0, y0, x1, y1, length = 0.045, col = col, lwd = lwd)
lab <- function(x, y, s) tx(x, y, s, P_SMALL, 3, "grey40")

shot <- function(img, xl, yb, h) {
  w <- h * asp(img)
  rasterImage(img, xl, yb, xl + w, yb + h, interpolate = TRUE)
  rect(xl, yb, xl + w, yb + h, border = "grey70", lwd = 0.6)
  invisible(w)
}

pan <- function(xl, yb, w, h, xlim, ylim) {
  list(X = function(x) xl + (pmin(pmax(x, xlim[1]), xlim[2]) - xlim[1]) / diff(xlim) * w,
       Y = function(y) yb + (pmin(pmax(y, ylim[1]), ylim[2]) - ylim[1]) / diff(ylim) * h,
       xl = xl, yb = yb, w = w, h = h, xlim = xlim, ylim = ylim)
}
axes <- function(p, xat, yat, xlabs = xat, ylabs = yat, xtitle = "", ytitle = "") {
  segments(p$xl, p$yb, p$xl + p$w, p$yb, col = "grey45", lwd = 0.6)
  segments(p$xl, p$yb, p$xl, p$yb + p$h, col = "grey45", lwd = 0.6)
  for (i in seq_along(xat)) {
    x <- p$X(xat[i])
    segments(x, p$yb, x, p$yb - 0.8, col = "grey45", lwd = 0.6)
    tx(x, p$yb - 2.6, xlabs[i], P_SMALL, 1, "grey30")
  }
  for (i in seq_along(yat)) {
    y <- p$Y(yat[i])
    segments(p$xl, y, p$xl - 0.8, y, col = "grey45", lwd = 0.6)
    tx(p$xl - 1.6, y, ylabs[i], P_SMALL, 1, "grey30", adj = c(1, .5))
  }
  if (nzchar(xtitle)) tx(p$xl + p$w/2, p$yb - 5.6, xtitle, P_BODY, 1, "grey20")
  if (!identical(ytitle, "")) {
    text(p$xl - 6.6, p$yb + p$h/2, ytitle, cex = P_BODY, col = "grey20", srt = 90)
  }
}
ribbon <- function(p, x, lo, hi, col) {
  polygon(c(p$X(x), rev(p$X(x))), c(p$Y(lo), rev(p$Y(hi))), col = col, border = NA)
}
curve_ <- function(p, x, y, col, lwd = 0.9, lty = 1)
  lines(p$X(x), p$Y(y), col = col, lwd = lwd, lty = lty)

draw_all <- function() {

  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(c(0, W_MM), c(0, H_MM), xaxs = "i", yaxs = "i")   # units = mm

  ## Two measures, deliberately different. The workflow block is inset and
  ## centred (equal 12 mm margins); the plot row keeps the full measure.
  ## The schematic is context, the plots are the result.
  WX <- 12; WW <- 156                     # workflow block
  LX <- 4;  FW <- 172.8                   # plot row
  GAP <- 7                                # one gap, shared by every row

  ## ========================================== top: the framework =======
  BY <- 166; BH <- 26
  bw  <- (WW - 2 * GAP) / 3
  bxs <- c(WX, WX + bw + GAP, WX + 2 * (bw + GAP))
  mid <- bxs + bw / 2

  bx(bxs[1], BY, bw, BH, C$pb, C$pbB)
  tx(mid[1], BY + 21.2, "PBPK exposure", P_TITLE, 2, C$pbT)
  tx(mid[1], BY + 17.0, "Simcyp Simulator", P_BODY, 3)
  tx(mid[1], BY + 11.5,
     "Virtual populations: healthy, older,\ndiabetes, comorbidity, renal disease", P_BODY)
  tx(mid[1], BY + 4.2,
     expression("Out: " * italic(C)(italic(t)) * " per individual"), P_BODY, 3, "grey40")

  bx(bxs[2], BY, bw, BH, C$pd, C$pdB)
  tx(mid[2], BY + 21.2, "Pharmacodynamics", P_TITLE, 2, C$pdT)
  tx(mid[2], BY + 17.0,
     expression(italic(E)[max] * " / " * IC[50] * " / Hill / " * italic(prf)), P_BODY, 3)
  ## prf sits INSIDE the power, as in R/vd_engine.R:14 and 1.BEST7_TreatedFit.R:
  ##   drug_inhib <- Emax * C^hill / (C^hill + (prf * IC50)^hill)
  ## Writing it outside (prf . IC50^h) is a different model: with h = 3.16 and
  ## prf = 79.3 the effective IC50 would be 175 nM instead of 3458 nM.
  ## C, not C(t), on the right-hand side: with prf added, C(t) leaves only 1.3 mm
  ## clearance in a 47.3 mm box. inhibit(t) on the left still carries the time
  ## dependence, and C(t) is defined in the PBPK box beside it.
  tx(mid[2], BY + 11.5,
     expression(paste("inhibit(", italic(t), ") = ", italic(E)[max],
                      italic(C)^italic(h), " / (",
                      italic(C)^italic(h), " + ",
                      group("(", italic(prf) %.% IC[50], ")")^italic(h), ")")), P_EQ)
  tx(mid[2], BY + 4.2,
     expression("Out: fractional inhibition of " * pi), P_BODY, 3, "grey40")

  bx(bxs[3], BY, bw, BH, C$vd, C$vdB)
  tx(mid[3], BY + 21.2, "Viral dynamics", P_TITLE, 2, C$vdT)
  tx(mid[3], BY + 17.0,
     expression("Target-cell-limited: " * italic(S) * " " * italic(R) * " " *
                italic(I)[E] * " " * italic(I)[P] * " " * italic(V)), P_BODY, 3)
  tx(mid[3], BY + 12.7, expression("Innate (" * phi * ", " * delta * ") and"), P_BODY)
  tx(mid[3], BY + 9.5,
     expression("acquired (" * italic(m) * ", " * tau * ") immunity"), P_BODY)
  tx(mid[3], BY + 4.2,
     expression("Out: " * italic(V)(italic(t)) * " per individual"), P_BODY, 3, "grey40")

  ar(bxs[1] + bw, BY + BH/2, bxs[2], BY + BH/2)
  lab((bxs[1] + bw + bxs[2]) / 2, BY + BH/2 + 3.4, expression(italic(C)(italic(t))))
  ar(bxs[2] + bw, BY + BH/2, bxs[3], BY + BH/2)
  lab((bxs[2] + bw + bxs[3]) / 2, BY + BH/2 + 3.4, "Effect")

  ## ---- the governing system, and what is derived from it --------------
  ## Both boxes sit on the same frame as the chain above: left edge WX,
  ## right edge WX + WW, one shared GAP between them.
  SY <- 132; SH <- 29
  sw <- 90; ow <- WW - sw - GAP            # 59
  sx <- WX;  ox <- WX + sw + GAP

  bx(sx, SY, sw, SH, "white", "grey55", 0.7)
  tx(sx + sw/2, SY + 25.6, "Target-cell-limited system", P_TITLE, 2, "grey15")
  tx(sx + sw/2, SY + 20.9,
     expression(d*italic(S)/d*italic(t) == -beta~italic(S)~italic(V) -
                phi~italic(I)[P]~italic(S) + rho~italic(R)), P_EQ)
  tx(sx + sw/2, SY + 16.7,
     expression(d*italic(R)/d*italic(t) == phi~italic(I)[P]~italic(S) - rho~italic(R)), P_EQ)
  tx(sx + sw/2, SY + 12.5,
     expression(d*italic(I)[E]/d*italic(t) == beta~italic(S)~italic(V) - kappa~italic(I)[E]), P_EQ)
  tx(sx + sw/2, SY + 8.3,
     expression(d*italic(I)[P]/d*italic(t) == kappa~italic(I)[E] -
                (delta + italic(m)(italic(t)))~italic(I)[P]), P_EQ)
  tx(sx + sw/2, SY + 3.9,
     expression(d*italic(V)/d*italic(t) == pi~(1 - "inhibit"*(italic(t)))~italic(I)[P] -
                gamma~italic(V)), P_EQ)

  bx(ox, SY, ow, SH, C$out, C$outB, 0.7)
  tx(ox + ow/2, SY + 25.6, "Predicted outcomes", P_TITLE, 2, "grey15")
  tx(ox + ow/2, SY + 20.6, "Viral load at end of treatment", P_BODY)
  tx(ox + ow/2, SY + 16.7, "Rebound probability and size", P_BODY)
  tx(ox + ow/2, SY + 12.8, "Suppression from pre-treatment peak", P_SMALL)
  tx(ox + ow/2, SY + 9.0, "Time to negativity", P_BODY)
  tx(ox + ow/2, SY + 4.7,
     expression(log[10] * " " * italic(S) * "/" * italic(R) *
                " at end of treatment"), P_SMALL)

  ar(mid[3], BY, mid[3], SY + SH)
  ar(sx + sw, SY + 12.8, ox, SY + 12.8)

  ## ---- the data, used once ---------------------------------------------
  DY <- 106; DH <- 19
  bx(WX, DY, WW, DH, C$dat, C$datB, 0.7)
  tx(WX + WW/2, DY + 15.8, "Data used once, to fit the parameters", P_TITLE, 2, C$datT)

  colx <- WX + WW * c(.125, .375, .625, .875)
  nm <- c("Untreated cohorts", "Treated cohort", "In vitro potency", "Clinical PK")
  bdt <- c("Mainland China n = 1,721\nHong Kong n = 104\nIntrinsic viral kinetics",
           "Singapore Omicron n = 791\n(48 with 4 or more readings)\nTreatment-modulated immunity",
           "Emax, IC50 and Hill fixed\nfrom published assays\nPharmacodynamic layer",
           "Published nirmatrelvir-ritonavir\nPK in Chinese adults\nPBPK verification")
  for (i in seq_along(colx)) {
    tx(colx[i], DY + 11.3, nm[i], P_BODY, 2, "grey15")
    tx(colx[i], DY + 6.0, bdt[i], P_SMALL)
  }
  ## Arrows the same length as those inside the chain, about 6 mm.
  for (x in colx) ar(x, DY + DH + 0.6, x, SY - 0.8)

  ## ========================================== middle: the platform =====
  ## On the workflow measure, so the upper two thirds read as one block.
  band <- function(img, ytop) {
    h <- WW / asp(img); shot(img, WX, ytop - h, h); ytop - h
  }
  y <- band(S_HEAD, 102.0)
  y <- band(S_BANN, y - 2.5)
  y <- band(S_TILE, y - 2.5)

  ## ========================================== bottom: three outputs ====
  ## Full measure and half again the height of Option J: this is the result.
  PW  <- (FW - 12) / 3            # 53.6 mm per panel
  x0  <- LX + (0:2) * (PW + 6)
  PYB <- 14; PHH <- 31            # plot box: y 14 .. 45
  PXO <- 11                       # room for the y axis title and labels
  TITY <- 49.0

  ## -- 1. PBPK exposure
  ymax1 <- 2 * ceiling(max(PK_NIR$hi, PK_RIT$hi) / 2)
  p1 <- pan(x0[1] + PXO, PYB, PW - PXO, PHH, c(0, 156), c(0, ymax1))
  ribbon(p1, PK_RIT$time, PK_RIT$lo, PK_RIT$hi, ORNG_L)
  ribbon(p1, PK_NIR$time, PK_NIR$lo, PK_NIR$hi, BLUE_L)
  curve_(p1, PK_RIT$time, PK_RIT$mid, ORNG)
  curve_(p1, PK_NIR$time, PK_NIR$mid, BLUE)
  axes(p1, xat = c(0, 48, 96, 156), yat = seq(0, ymax1, by = 2),
       xtitle = "Time (h)",
       ytitle = "Plasma concentration (mg/L)")
  tx(p1$xl + 1.5, p1$yb + p1$h - 1.6, "Nirmatrelvir", P_SMALL, 1, BLUE, adj = c(0, .5))
  tx(p1$xl + 1.5, p1$yb + p1$h - 4.2, "Ritonavir",    P_SMALL, 1, ORNG_T, adj = c(0, .5))
  tx(x0[1] + PW/2, TITY, "Plasma exposure, 300 mg BID", P_PANEL, 2, "grey15")

  ## -- 2. viral load under treatment from day 3
  p2 <- pan(x0[2] + PXO, PYB, PW - PXO, PHH, c(0, 22), c(1, 9.4))
  rect(p2$X(T_TRT), p2$yb, p2$X(T_STOP), p2$yb + p2$h, col = "#E8F1FA", border = NA)
  ribbon(p2, bd$time, bd$q05, bd$q95, BLUE_L)
  ribbon(p2, bd$time, bd$q25, bd$q75, BLUE_M)
  segments(p2$X(T_ONS), p2$yb, p2$X(T_ONS), p2$yb + p2$h,
           col = "grey55", lwd = 0.6, lty = 2)
  segments(p2$xl, p2$Y(LOD), p2$xl + p2$w, p2$Y(LOD), col = GOLD, lwd = 0.6, lty = 3)
  curve_(p2, bd$time, bd$q50, BLUE, 1.1)
  axes(p2, xat = c(0, 5, 10, 15, 20), yat = c(2, 4, 6, 8),
       xtitle = "Days since infection",
       ytitle = expression("Viral load (log"[10]*" copies/ml)"))
  ## Onset goes low, beside its own dashed line: level with "Treatment" the
  ## two labels collide (the window opens three days after onset), and a row
  ## lower the rising curve runs straight through the word. Down here the
  ## panel is empty, and the dashed line still ties the label to the event.
  tx(p2$X(T_ONS) + 0.8, p2$yb + 5.0, "Onset", P_SMALL, 1, "grey45", adj = c(0, .5))
  tx(p2$X((T_TRT + T_STOP)/2), p2$yb + p2$h - 1.6, "Treatment",
     P_SMALL, 1, BLUE, adj = c(.5, .5))
  tx(p2$xl + p2$w, p2$Y(LOD) + 1.6, "LOD", P_SMALL, 1, GOLD, adj = c(1, .5))
  tx(x0[2] + PW/2, TITY, "Viral load, treatment from day 3", P_PANEL, 2, "grey15")

  ## -- 3. the same chain, run for each patient group
  p3 <- pan(x0[3] + PXO, PYB, PW - PXO, PHH, c(0, 22), c(1, 9.4))
  rect(p3$X(T_TRT), p3$yb, p3$X(T_STOP), p3$yb + p3$h, col = "#F2F4F6", border = NA)
  segments(p3$xl, p3$Y(LOD), p3$xl + p3$w, p3$Y(LOD), col = GOLD, lwd = 0.6, lty = 3)
  ## Diabetes and comorbidity declare the same PBPK profile, so their median
  ## curves very nearly coincide and a solid amber line hides the green
  ## underneath it entirely. Comorbidity is dashed and drawn last, which lets
  ## both read without pretending the two differ more than they do.
  GRP_LTY <- c(1, 1, 1, 2)
  for (i in c(1, 2, 3, 4))
    curve_(p3, GRP_MED[[i]]$time, GRP_MED[[i]]$v, GRP_COL[i], 1.0, GRP_LTY[i])
  axes(p3, xat = c(0, 5, 10, 15, 20), yat = c(2, 4, 6, 8),
       xtitle = "Days since infection",
       ytitle = expression("Viral load (log"[10]*" copies/ml)"))
  ## legend upper right, where every curve has already reached the LOD
  for (i in seq_along(GRP_NAME))
    tx(p3$xl + p3$w - 0.8, p3$yb + p3$h - 1.6 - (i - 1) * 2.6,
       GRP_NAME[i], P_SMALL, 1, GRP_TXT[i], adj = c(1, .5))
  tx(x0[3] + PW/2, TITY, "Median viral load by patient group", P_PANEL, 2, "grey15")
}

png_path <- file.path(OUT, "Graphical_abstract_optionK.png")
pdf_path <- file.path(OUT, "Graphical_abstract_optionK.pdf")

agg_png(png_path, width = W_MM * MM, height = H_MM * MM, units = "in",
        res = RES, background = "white")
draw_all(); dev.off()

ok <- TRUE
tryCatch({
  cairo_pdf(pdf_path, width = W_MM * MM, height = H_MM * MM, bg = "white")
  draw_all(); dev.off()
}, error = function(e) { ok <<- FALSE; message("cairo_pdf failed: ", conditionMessage(e)) })
if (!ok) {
  pdf(pdf_path, width = W_MM * MM, height = H_MM * MM, bg = "white", useDingbats = FALSE)
  draw_all(); dev.off()
}

cat(sprintf("onset %.2f d   treatment %.2f-%.2f d\n", T_ONS, T_TRT, T_STOP))
cat(sprintf("nirmatrelvir median peak %.2f mg/L   ritonavir %.2f mg/L\n",
            max(PK_NIR$mid), max(PK_RIT$mid)))
cat("wrote:", png_path, "\n")
cat("wrote:", pdf_path, "\n")
