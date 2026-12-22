# ---------------------------------------------------------------------------
# PBPK-PD-VD simulation engine (forward simulation of the fitted model).
# Self-contained: sourced by the app and by background workers (callr).
# Needs R/vd_spec.R to be sourced first.
# ---------------------------------------------------------------------------

.expit <- function(x) 1 / (1 + exp(-x))

# Treated PBPK-PD-VD ODE, as in 1.BEST7_TreatedFit.R (ode_pbpk_vd), parameterised
# so that kappa and the PD constants come from VD_SPEC.
vd_build_model <- function() {
  rxode2::rxode2({
    s_acq      <- 1.0 / (1.0 + exp(-(t - tau_acq) / kappa))
    drug_inhib <- Emax * C_plasma^hill / (C_plasma^hill + (prf * IC50)^hill)
    d/dt(S)  <- -beta * S * V - phi * S * IP + rho * R
    d/dt(R)  <-  phi * S * IP - rho * R
    d/dt(IE) <-  beta * S * V - ke * IE
    d/dt(IP) <-  ke * IE - (delta + m_acq * s_acq) * IP
    d/dt(V)  <-  pi_rate * (1 - drug_inhib) * IP - cl_v * V
    VLog     <- log10(V + 1e-10)
  })
}

# Same dynamics with an EFFECT-ANCHORED drug term, for PD sets whose effect was
# fitted as a fractional reduction in viral production with no concentration
# term (e.g. remdesivir, DisCoVeRy). `eps` is that fraction and `trt_on` is a
# 0/1 covariate marking the treatment window, so the PBPK profile sets only WHEN
# treatment acts, not how strongly. vd_build_model() above is left untouched so
# the reference drug keeps its exact compiled model and rxode2 cache entry.
vd_build_model_effect <- function() {
  rxode2::rxode2({
    s_acq      <- 1.0 / (1.0 + exp(-(t - tau_acq) / kappa))
    drug_inhib <- eps * trt_on
    d/dt(S)  <- -beta * S * V - phi * S * IP + rho * R
    d/dt(R)  <-  phi * S * IP - rho * R
    d/dt(IE) <-  beta * S * V - ke * IE
    d/dt(IP) <-  ke * IE - (delta + m_acq * s_acq) * IP
    d/dt(V)  <-  pi_rate * (1 - drug_inhib) * IP - cl_v * V
    VLog     <- log10(V + 1e-10)
  })
}

# Zhang et al. 2023 (CPT:PSP 12:1450-1460), best-fit model M7: target-cell limited
# with an eclipse phase and an immune compartment that INCREASES VIRAL CLEARANCE.
# Equations (3)-(7) of that paper. Two things differ from the reference model and
# matter for compatibility: the antiviral acts on INFECTION (beta), not production,
# and the immune term is an extra clearance of virus, not protection of cells.
# `eta` is the antiviral efficacy and `trt_on` the treatment window, so this class
# is effect-anchored by construction. State names avoid T, F and c, which are
# reserved or shadow base R.
# `eta` and `theta` are reserved by rxode2/nlmixr2 for random effects and THETAs,
# so the antiviral efficacy is `effinf` and the half-effect level is `fhalf`.
vd_build_model_tcle_immune <- function() {
  rxode2::rxode2({
    bt       <- (1 - effinf * trt_on) * beta
    d/dt(Tc) <- -bt * V * Tc
    d/dt(I1) <-  bt * V * Tc - k * I1
    d/dt(I2) <-  k * I1 - delta * I2
    d/dt(V)  <-  rho * I2 - c_v * V - phiI * V * Fi / (Fi + fhalf) - bt * V * Tc
    d/dt(Fi) <-  I2 - dFe * Fi
    VLog     <- log10(V + 1e-10)
  })
}

# Lingas et al. 2022 (J Antimicrob Chemother 77:1404-1412) and Neant et al. 2023
# (CPT:PSP 12:2027-2037): the DisCoVeRy age-stratified viral-kinetics model.
# Target-cell limited with an eclipse phase, splitting INFECTIOUS from
# NON-INFECTIOUS virus: only the fraction mu_inf of produced particles can infect
# a cell, while the measured viral load counts both. Two consequences matter here.
#
#  1. The observation is scaled: VLog is log10(f_scale * (Vi + Vni)), because the
#     published data are copies per 10^4 cells, not total particles. f_scale is a
#     fixed constant of the model, not a fitted parameter.
#  2. Only Vi infects cells, so dTc/dt and dI1/dt use Vi alone.
#
# The antiviral reduces viral PRODUCTION p by the fraction effprod, so this class
# is compatible with production-acting PD sets. It is effect-anchored by
# construction: the papers fitted a constant fractional reduction with no
# concentration-effect term, so there is no exposure form to offer.
# `p` is rxode2-safe but single letters invite collisions, so the production rate
# is `p_prod`, the infectious fraction `mu_inf`, the clearance `c_v` and the
# observation scaling `f_scale`. `eta`/`theta` are reserved, hence `effprod`.
vd_build_model_tcle_split <- function() {
  rxode2::rxode2({
    pt        <- (1 - effprod * trt_on) * p_prod
    d/dt(Tc)  <- -beta * Tc * Vi
    d/dt(I1)  <-  beta * Tc * Vi - k * I1
    d/dt(I2)  <-  k * I1 - delta * I2
    d/dt(Vi)  <-  mu_inf * pt * I2 - c_v * Vi
    d/dt(Vni) <-  (1 - mu_inf) * pt * I2 - c_v * Vni
    VLog      <- log10(f_scale * (Vi + Vni) + 1e-10)
  })
}

# ---- equation classes --------------------------------------------------------
# A registry entry (models/<id>/model.json) names its "class"; the equations for
# that class live here. Model files never carry executable code, so adding a class
# means adding a builder below, not sourcing R from a data folder.
VD_BUILDERS <- list(
  rtcl_acq     = list(exposure = vd_build_model, effect = vd_build_model_effect),
  # the antiviral enters as (1 - eta*H(t)) on beta, so only the effect anchor exists
  tcle_immune  = list(effect = vd_build_model_tcle_immune),
  # likewise (1 - epsilon*H(t)) on production: a fitted fraction, no concentration term
  tcle_split   = list(effect = vd_build_model_tcle_split)
)

# beta is never estimated directly in these published models: the paper reports R0
# and defines beta through it. The relation is part of the equations, so it lives
# here with the builders rather than in a model.json, keyed by class.
VD_BETA_FROM_R0 <- list(
  # Zhang: R0 = rho*beta*T0 / (delta*(c + beta*T0 + phi*F0/(F0+theta))), F0 = 0
  tcle_immune = function(v) v$R0 * v$delta * v$c_v / (v$T0 * (v$rho - v$R0 * v$delta)),
  # DisCoVeRy: R0 = beta*p*T0*mu / (c*delta)
  tcle_split  = function(v) v$R0 * v$c_v * v$delta / (v$p_prod * v$T0 * v$mu_inf)
)

vd_builder_for <- function(spec = VD_SPEC, anchor = "exposure") {
  b <- VD_BUILDERS[[spec$class]]
  if (is.null(b)) stop("No equations are registered for VD model class '", spec$class,
                       "'. Add a builder to VD_BUILDERS in R/vd_engine.R.")
  if (is.null(b[[anchor]])) stop("VD model class '", spec$class, "' has no ", anchor,
                                 "-anchored form.")
  b[[anchor]]
}

# ---- compatibility between a VD model, a PD set and a patient group ----------
# One place decides whether a combination may run, so the Simulation page, the
# Exploratory page and the background worker cannot disagree. Returns a list of
# {level, text}; any "error" means the combination must not be simulated.
vd_compat <- function(model, pd_set = NULL, host_id = NULL, drug = NULL) {
  out <- list()
  add <- function(level, text) out[[length(out) + 1L]] <<- list(level = level, text = text)
  mlab <- if (is.null(model$label)) model$id else model$label
  mt <- if (is.null(model$pd_target)) "production" else model$pd_target

  if (!is.null(pd_set)) {
    # 1. the drug must act on the process this model's drug term acts on
    if (!identical(pd_set$target, mt))
      add("error", sprintf(
        "This PD set acts on %s, but %s applies the antiviral to %s. The combination would simulate an effect the model cannot represent.",
        pd_set$target, mlab, mt))

    # 2. prf is a correction fitted alongside one model; it does not transfer
    if (identical(pd_set$anchor, "exposure") && !is.null(pd_set$fitted_with_model) &&
        !identical(pd_set$fitted_with_model, model$id))
      add("warn", sprintf(
        "The potency reduction factor (prf = %s) was fitted together with %s, not with this model. Used here it is an assumption, not a fitted value.",
        format(pd_set$prf), pd_set$fitted_with_model))

    # 3. parameter sets are not interchangeable across clinical settings.
    # Not when they were fitted WITH this model, though: then there is no transfer
    # to warn about, and the two cohort strings are two descriptions of one cohort.
    # Without this guard a validated pair would be told to treat itself as
    # exploratory purely because the two entries word the cohort differently.
    if (!identical(pd_set$fitted_with_model, model$id) &&
        !is.null(pd_set$cohort) && !is.null(model$cohort) && !identical(pd_set$cohort, model$cohort))
      add("info", sprintf(
        "PD values come from %s; this model was fitted to %s. Viral dynamics differ between settings, so treat the combination as exploratory.",
        pd_set$cohort, model$cohort))

    # 5. an effect-anchored set makes the exposure profile irrelevant
    if (identical(pd_set$anchor, "effect") && is.finite(pd_set$epsilon))
      add("warn", sprintf(
        "Effect-anchored PD: a fitted %.0f%% reduction while treatment runs. The PBPK profile sets when treatment acts, not how strongly, so a different profile or dose will not change the outcome.",
        100 * pd_set$epsilon))

    # the class must have equations for this anchor
    anchor <- if (identical(pd_set$anchor, "effect")) "effect" else "exposure"
    b <- VD_BUILDERS[[model$class]]
    if (is.null(b)) add("error", sprintf("No equations are registered for model class '%s'.", model$class))
    else if (is.null(b[[anchor]]))
      add("error", sprintf("%s has no %s-anchored form, so it cannot be driven by this PD set.",
                           mlab, anchor))
  }

  # 6. placeholder PD values must be visible on the result, not just in the library
  if (!is.null(drug) && isTRUE(drug$pd_placeholder))
    add("warn", sprintf("%s PD values are placeholders copied from nirmatrelvir: outcomes show its PK with nirmatrelvir-like potency.",
                        drug$antiviral$name))

  # 4. patient groups belong to the model that defines them
  if (!is.null(host_id) && nzchar(host_id) &&
      !(host_id %in% names(model$hosts)) && !(host_id %in% model$phenotypes$id))
    add("error", sprintf("'%s' is not a patient group of %s.", host_id, mlab))

  # a model other than the fitted reference is not the published one
  if (!identical(model$id, VD_DEFAULT_MODEL))
    add("info", sprintf("Viral dynamics from %s (%s), not the fitted reference model.",
                        mlab, if (is.null(model$cohort)) "literature" else model$cohort))
  out
}

vd_compat_errors <- function(x) Filter(function(i) identical(i$level, "error"), x)
vd_compat_ok <- function(x) length(vd_compat_errors(x)) == 0

# ---- validated vs exploratory combinations ----------------------------------
# A fitted PD parameter is only a fitted parameter inside the model it was fitted
# with. Carried into a different VD model it becomes an assumption, however
# plausible that assumption is. So the platform does not offer every registry
# entry for every drug: it sorts each (PD set, VD model) pair into one tier and
# shows only the validated ones unless the user asks for the rest.
#
# The tier is derived entirely from provenance already recorded on the PD set
# (`fitted_with_model`, `evidence`, `target`), so nothing new enters the run-id
# hash and the tier of a stored run can be recomputed from its spec.
VD_TIER_LABELS <- c(validated   = "Validated",
                    exploratory = "Exploratory",
                    unavailable = "Not available")

vd_validation <- function(model, pd_set = NULL) {
  mlab <- if (is.null(model$label)) model$id else model$label
  mt   <- if (is.null(model$pd_target)) "production" else model$pd_target
  res  <- function(t, why) list(tier = t, label = unname(VD_TIER_LABELS[[t]]), why = why)

  if (is.null(pd_set))
    return(res("unavailable", "No PD parameter set is selected."))

  # acting on different processes is a structural mismatch, not a transfer
  if (!identical(pd_set$target, mt))
    return(res("unavailable", sprintf(
      "These PD values act on %s, while %s applies the antiviral to %s.",
      pd_set$target, mlab, mt)))

  # the class must have equations for this set's anchor
  anchor <- if (identical(pd_set$anchor, "effect")) "effect" else "exposure"
  b <- VD_BUILDERS[[model$class]]
  if (is.null(b) || is.null(b[[anchor]]))
    return(res("unavailable", sprintf(
      "%s has no %s-anchored form, so it cannot be driven by this PD set.", mlab, anchor)))

  # Placeholder values are not this drug's values, so no model can be validated
  # with them. They stay runnable -- stored runs must keep reproducing -- but only
  # ever as an exploratory combination.
  if (identical(pd_set$evidence, "placeholder"))
    return(res("exploratory", paste(
      "These PD values are placeholders copied from another drug, not values measured",
      "or fitted for this one, so no combination using them is validated.")))

  fw <- pd_set$fitted_with_model
  if (is.null(fw) || !nzchar(fw))
    return(res("exploratory", paste(
      "The PD values do not record which viral-dynamics model they were fitted with,",
      "so no combination can be called validated.")))

  if (identical(fw, model$id))
    return(res("validated", sprintf(
      "The PD values were fitted together with %s%s.", mlab,
      if (is.null(pd_set$cohort)) "" else paste(", on", pd_set$cohort))))

  res("exploratory", sprintf(
    paste("The PD values were fitted with '%s', not with %s. Used here, the fitted",
          "drug effect becomes an assumption about a different model's dynamics."),
    fw, mlab))
}

# The tier of a stored outcome run, recomputed from its spec. Nothing about the
# tier is stored, so re-reading an old run labels it by today's provenance.
vd_spec_validation <- function(spec) {
  m <- tryCatch(vd_load_model(spec_vd_model(spec)), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  d <- tryCatch(drug_get(spec_vd_drug(spec)), error = function(e) NULL)
  if (is.null(d)) return(NULL)
  vd_validation(m, drug_pd_set(d, spec_pd_set(spec, d)))
}

vd_is_validated <- function(model, pd_set = NULL)
  identical(vd_validation(model, pd_set)$tier, "validated")

# Sort the whole registry into tiers for one PD set. Returns a list of three
# named character vectors (names are model labels, values are ids), in registry
# order, for building a grouped selector.
vd_models_by_tier <- function(pd_set, ids = vd_model_ids()) {
  out <- list(validated = character(), exploratory = character(), unavailable = character())
  for (id in ids) {
    m <- tryCatch(vd_load_model(id), error = function(e) NULL)
    if (is.null(m)) next
    t <- vd_validation(m, pd_set)$tier
    out[[t]] <- c(out[[t]], stats::setNames(id, if (is.null(m$label)) id else m$label))
  }
  out
}

# Is this PD set effect-anchored (no concentration-effect relationship)?
vd_is_effect_anchored <- function(pd_set) !is.null(pd_set) && identical(pd_set$anchor, "effect")

# Per-subject effect fraction. IIV is drawn on the logit scale, which keeps eps in
# (0, 1); the published model states epsilon is logit-normal. Only applied when the
# set carries a usable SD -- see the open [CHECK] in docs/literature_extraction_sheet.md
# on whether the reported SD is on that scale.
vd_sample_eps <- function(n, pd_set, seed) {
  e <- pd_set$epsilon
  sd <- pd_set$epsilon_iiv_sd
  if (!is.finite(e)) stop("Effect-anchored PD set '", pd_set$id, "' has no epsilon.")
  if (is.null(sd) || !is.finite(sd) || sd <= 0) return(rep(e, n))
  set.seed(seed + 2)                                  # own stream: leaves existing draws untouched
  stats::plogis(stats::rnorm(n, stats::qlogis(e), sd))
}

# ---- PK input: Simcyp nirmatrelvir (with ritonavir) profiles -> nM, hours -> days
vd_pk_from_pbpk <- function(pbpk_res, unit = "mg/L", mw = VD_SPEC$pd$MW) {
  p <- pbpk_res$profiles[pbpk_res$profiles$series == "sub_inh", c("id", "time", "conc")]
  if (is.null(mw) || !is.finite(mw)) mw <- VD_SPEC$pd$MW
  to_nM <- switch(unit, "mg/L" = 1e6 / mw, "ng/mL" = 1e3 / mw, "nM" = 1,
                  stop("Unknown concentration unit: ", unit))
  p$C_nM <- pmax(0, p$conc) * to_nM
  p$t_day <- p$time / 24
  demo <- pbpk_res$demo
  list(profiles = split(p[, c("t_day", "C_nM")], p$id), demo = demo)
}

# A PK input that carries no concentrations: a flat zero profile over a long horizon.
#
# This is ONLY valid for an effect-anchored PD set. Such a set is a fitted fractional
# reduction that applies while treatment runs, with no concentration-effect term, so
# the exposure profile contributes the treatment WINDOW and nothing else -- and the
# window comes from t_trt and the course length, not from the profile. Feeding zeros
# therefore changes no result; it simply removes the requirement for a PBPK run that
# the model would not read.
#
# For an exposure-anchored set this would silently simulate a patient who received no
# drug, so vd_worker() refuses the combination rather than calling this.
vd_pk_window_only <- function() {
  list(profiles = list(`1` = data.frame(t_day = c(0, 1000), C_nM = c(0, 0))), demo = NULL)
}

# ---- individual parameters ------------------------------------------------------
vd_sample_params <- function(n, host_id, draws_dir = ".", seed = 1) {
  set.seed(seed)
  sp <- VD_SPEC
  ctl <- sp$control
  if (host_id %in% VD_PHENOTYPES$id) {
    ph <- VD_PHENOTYPES[VD_PHENOTYPES$id == host_id, ]
    base <- c(beta = exp(ctl$tBeta), pi_rate = exp(ctl$tPi), phi = exp(ctl$tPhi),
              delta = ctl$delta, m_acq = ctl$m_acq, tau_acq = ctl$tau_acq)
    out <- data.frame(id = seq_len(n), rho = exp(ctl$tRho))
    for (nm in names(VD_PHENO_IIV_SD))
      out[[nm]] <- base[[nm]] * ph[[nm]] * exp(stats::rnorm(n, 0, VD_PHENO_IIV_SD[[nm]]))
    out$prf <- sp$typical[["prf"]]
    attr(out, "hyper") <- list(phenotype = host_id)
    return(out)
  }
  host <- VD_HOSTS[[host_id]]
  if (is.null(host)) stop("Unknown host: ", host_id)
  pM <- sp$latent0[["pM"]]; pT <- sp$latent0[["pTau"]]; hyper <- list(draw = NA)
  if (!is.null(host$draws)) {
    f <- file.path(draws_dir, host$draws)
    if (!file.exists(f)) stop("Posterior draws not found: ", f)
    d <- readRDS(f)
    b_dv <- d[[grep("_dV$", names(d))[1]]]; b_ttn <- d[[grep("_TTN$", names(d))[1]]]
    k <- sample.int(length(b_dv), 1)                       # one draw per run, as in the scripts
    pM <- pM - 0.5 * b_dv[k]; pT <- pT + 0.5 * b_ttn[k]
    hyper <- list(draw = k, beta_dV = b_dv[k], beta_TTN = b_ttn[k])
  }
  eta_pi <- stats::rnorm(n, 0, sp$omega_vd_sd[["eta.pi"]])
  eta_m <- stats::rnorm(n, 0, sqrt(sp$omega_imm_var[["eta.m"]]))
  eta_t <- stats::rnorm(n, 0, sqrt(sp$omega_imm_var[["eta.tau"]]))
  b <- sp$bounds
  out <- data.frame(
    id = seq_len(n),
    beta = exp(ctl$tBeta), pi_rate = exp(ctl$tPi + eta_pi), phi = exp(ctl$tPhi),
    rho = exp(ctl$tRho), delta = ctl$delta,
    m_acq = exp(b$m[1] + diff(b$m) * .expit(pM + eta_m)),
    tau_acq = exp(b$tau[1] + diff(b$tau) * .expit(pT + eta_t)) * host$tau_mult,
    prf = exp(b$prf[1] + diff(b$prf) * .expit(sp$latent0[["pPrf"]]))
  )
  hyper$pM <- pM; hyper$pTau <- pT
  attr(out, "hyper") <- hyper
  out
}

vd_host_settings <- function(host_id, spec = VD_SPEC) {
  if (host_id %in% spec$phenotypes$id) spec$pheno_settings else spec$hosts[[host_id]]
}

# Parameters for a registry entry that reports plain parameter values (any class
# other than the fitted reference). Three things happen here:
#
#  1. A patient group may override the entry's parameters. The DisCoVeRy model is
#     age-stratified on delta, and because beta is derived FROM delta the two age
#     groups also get different beta at the same R0, so the override has to be
#     applied before beta is computed.
#  2. Where the paper published omegas, they are drawn as log-normal variability
#     on the natural scale. This uses its own RNG stream (seed + 3), so no
#     existing draw moves. An entry with no `params_iiv` calls the RNG not at all
#     and stays a fixed-effects, identical-patients simulation as before.
#  3. beta is derived from R0 by the relation for this class (VD_BETA_FROM_R0),
#     per subject, after the variability has been applied.
vd_sample_typical <- function(n, spec, host_id = NULL, seed = NULL) {
  p <- spec$params
  if (is.null(p)) stop("VD model '", spec$id, "' has no params block to simulate from.")
  iiv <- spec$params_iiv
  h <- if (is.null(host_id)) NULL else spec$hosts[[host_id]]
  if (!is.null(h)) {
    if (!is.null(h$params))     p   <- utils::modifyList(p, h$params)
    if (!is.null(h$params_iiv)) iiv <- utils::modifyList(if (is.null(iiv)) list() else iiv, h$params_iiv)
  }
  v <- lapply(p, as.numeric)

  sds <- Filter(function(s) is.finite(s) && s > 0, lapply(if (is.null(iiv)) list() else iiv, as.numeric))
  if (length(sds)) {
    if (is.null(seed) || !is.finite(seed))
      stop("VD model '", spec$id, "' has between-patient variability but no seed was supplied.")
    set.seed(seed + 3)                                # own stream: leaves existing draws untouched
    for (nm in names(sds)) {
      if (is.null(v[[nm]]))
        stop("VD model '", spec$id, "' has variability on '", nm, "' but no value for it.")
      v[[nm]] <- v[[nm]] * exp(stats::rnorm(n, 0, sds[[nm]]))
    }
  }

  if (!is.null(v$R0) && is.null(v$beta)) {
    bf <- VD_BETA_FROM_R0[[spec$class]]
    if (is.null(bf)) stop("VD model class '", spec$class, "' reports R0 but no R0-to-beta ",
                          "relation is registered for it in VD_BETA_FROM_R0.")
    v$beta <- bf(v)
  }
  out <- data.frame(id = seq_len(n))
  for (nm in spec$solve$subject_params) {
    if (is.null(v[[nm]])) stop("VD model '", spec$id, "' is missing parameter '", nm, "'.")
    out[[nm]] <- v[[nm]]                              # a scalar recycles; a varying parameter does not
  }
  attr(out, "hyper") <- list(typical = !length(sds), model = spec$id,
                             host = host_id, varying = names(sds))
  out
}

# ---- per-subject read-outs (calc_metrics_one in the scripts + paper definitions)
vd_metrics <- function(time, vlog, t_trt, t_stop, sp = VD_SPEC) {
  i_on <- which(time >= t_trt & time <= t_stop)
  vmin <- if (length(i_on)) min(vlog[i_on]) else NA_real_
  i_late <- which(time >= t_stop & time <= sp$time_max)
  vmax <- if (length(i_late)) max(vlog[i_late]) else NA_real_
  dV <- if (is.finite(vmin) && is.finite(vmax)) max(0, vmax - vmin) else NA_real_
  # "Time to negative" means negative again, after having been positive. One entry
  # (DisCoVeRy) starts from a single infected cell and NO virus at all, so the
  # whole pre-growth stretch sits below the LOD and would otherwise be reported as
  # clearance on day 0. Only below-LOD stretches that begin after the viral load
  # has first reached the LOD count. For an entry whose first point is already at
  # or above it -- the reference model starts at V0 = 97 -- nothing is excluded and
  # the result is unchanged.
  below <- vlog < sp$lod
  first_up <- which(vlog >= sp$lod)
  if (!length(first_up)) below[] <- FALSE
  else if (first_up[1] > 1L) below[seq_len(first_up[1] - 1L)] <- FALSE
  ttn <- NA_real_
  if (any(below)) {
    need <- ceiling(sp$ttn_need_days / max(stats::median(diff(time)), 1e-6))
    r <- rle(below); ends <- cumsum(r$lengths); starts <- c(1, utils::head(ends, -1) + 1)
    ok <- which(r$values & r$lengths >= need)
    if (length(ok)) ttn <- time[starts[ok[1]]] - t_trt
  }
  # clinical read-outs use VL floored at the LOD (as in the published plots);
  # dV and rebound use the unfloored model output, as in the scripts
  i_pre <- which(time <= t_trt)
  peak_pre <- if (length(i_pre)) max(pmax(vlog[i_pre], sp$lod)) else NA_real_
  nadir <- if (is.finite(vmin)) max(vmin, sp$lod) else NA_real_
  c(rebound = as.integer(is.finite(dV) && dV >= sp$rebound_threshold), dV = dV, ttn = ttn,
    vmin_on = vmin, vmax_late = vmax,
    vl_eot = max(stats::approx(time, vlog, xout = t_stop, rule = 2)$y, sp$lod),
    peak_pre = peak_pre,
    suppression = if (is.finite(peak_pre) && peak_pre > sp$lod) 100 * (peak_pre - nadir) / peak_pre else NA_real_)
}

# ---- user-defined parameter sets (Exploratory Analysis) ---------------------------------
# Natural-scale values for all model parameters, plus SDlog for log-normal IIV on the natural scale.
vd_default_custom <- function(pd = NULL) {
  sp <- VD_SPEC; c0 <- sp$control
  if (!is.null(pd)) {             # another drug from the Drug Library: its PD values replace nirmatrelvir's
    sp$pd$Emax <- pd$Emax; sp$pd$IC50_nM <- pd$IC50; sp$pd$hill <- pd$hill; sp$typical[["prf"]] <- pd$prf
  }
  list(
    beta = exp(c0$tBeta), pi_rate = exp(c0$tPi), phi = exp(c0$tPhi), rho = exp(c0$tRho), delta = c0$delta,
    ke = c0$ke, cl_v = c0$c, V0 = 97,
    m_acq = sp$typical[["m_acq"]], tau_acq = sp$typical[["tau_acq"]], kappa = sp$kappa,
    Emax = sp$pd$Emax, IC50 = sp$pd$IC50_nM, hill = sp$pd$hill, prf = sp$typical[["prf"]],
    # defaults reproduce the effective spread of the fitted (script) model: IIV on pi only
    sd = c(beta = 0, pi_rate = sp$omega_vd_sd[["eta.pi"]], phi = 0, delta = 0, m_acq = 0, tau_acq = 0, prf = 0)
  )
}

vd_sample_custom <- function(n, cu, seed = 1) {
  set.seed(seed)
  out <- data.frame(id = seq_len(n), rho = cu$rho)
  for (nm in c("beta", "pi_rate", "phi", "delta", "m_acq", "tau_acq", "prf")) {
    sd <- if (!is.null(cu$sd[[nm]])) cu$sd[[nm]] else 0
    out[[nm]] <- cu[[nm]] * exp(stats::rnorm(n, 0, sd))
  }
  attr(out, "hyper") <- list(custom = TRUE)
  out
}

# Profile with the median nirmatrelvir AUC: the PK used for a single representative patient.
vd_median_profile <- function(pk) {
  auc <- vapply(pk$profiles, function(p) sum(diff(p$t_day) * utils::head(p$C_nM, -1)), numeric(1))
  names(pk$profiles)[which.min(abs(auc - stats::median(auc)))]
}

# ---- main simulation ---------------------------------------------------------------
# pk: output of vd_pk_from_pbpk(); trt_len_days: course length; day_after_onset: start of
# treatment in days after symptom onset (infection time = incubation + this).
# custom: optional user-defined parameter list (vd_default_custom()); exposure_mult scales C(t).
vd_simulate <- function(n, host_id, pk, day_after_onset, trt_len_days, draws_dir = ".",
                        seed = 2025, chunk = 1000, keep_traj = 60, progress = function(...) NULL,
                        model = NULL, incub_median = NULL, incub_vary = TRUE,
                        custom = NULL, exposure_mult = 1, profile_ids = NULL, pd = NULL,
                        pd_set = NULL, spec = VD_SPEC) {
  sp <- spec                                  # which registry entry to simulate
  if (is.null(incub_median)) incub_median <- sp$incubation$median
  # pd_set: the full PD record (R/drugs.R). Only its anchor is used here; the values
  # still come through `pd`, so the exposure-anchored path is unchanged.
  eff <- vd_is_effect_anchored(pd_set) && is.null(custom)
  # pd: PD values of a drug other than the reference (Drug Library); NULL = fitted nirmatrelvir values
  if (!is.null(pd) && is.null(custom) && !eff) {
    sp$pd$Emax <- pd$Emax; sp$pd$IC50_nM <- pd$IC50; sp$pd$hill <- pd$hill
  }
  hs <- if (is.null(custom)) vd_host_settings(host_id, sp) else
    list(state0 = c(S = 1e7, R = 0, IE = 1e-6, IP = 0, V = custom$V0), dt = 0.1)
  if (is.null(model)) model <- vd_builder_for(sp, if (eff) "effect" else "exposure")()
  # The reference class keeps its own parameter path, untouched. Another registry
  # entry supplies its parameters through the generic typical-patient sampler.
  ref_class <- identical(sp$class, "rtcl_acq")
  if (ref_class) {
    pars <- if (is.null(custom)) vd_sample_params(n, host_id, draws_dir, seed) else vd_sample_custom(n, custom, seed)
    if (!is.null(pd) && is.null(custom) && !eff) pars$prf <- pd$prf
    if (eff) {
      pars$eps <- vd_sample_eps(n, pd_set, seed)
      pars$prf <- NA_real_   # prf is a correction to an in vitro IC50; it has no meaning here
    }
  } else {
    pars <- vd_sample_typical(n, sp, host_id, seed)
    pars[[sp$solve$effect_param]] <- if (eff) vd_sample_eps(n, pd_set, seed) else 0
  }
  set.seed(seed + 1)
  prof_ids <- if (is.null(profile_ids)) names(pk$profiles) else profile_ids
  pars$profile <- as.integer(if (length(prof_ids) == 1) rep(prof_ids, n) else
    sample(prof_ids, n, replace = length(prof_ids) < n))
  # infection -> symptom onset: log-normal around the chosen median (SDlog 0.35), or fixed for everyone
  pars$incub <- if (isTRUE(incub_vary)) stats::rlnorm(n, log(incub_median), sp$incubation$sdlog) else rep(incub_median, n)
  pars$t_trt <- pars$incub + day_after_onset
  pars$t_stop <- pars$t_trt + trt_len_days
  tgrid <- seq(0, sp$time_max, by = hs$dt)
  # Pharmacological delay between starting treatment and the drug acting. The
  # DisCoVeRy model fits one: the active triphosphate has a ~24 h terminal
  # half-life and reaches steady state around day 4, so the fitted effect begins
  # tau days after the first dose. The whole window shifts, keeping the effect's
  # duration equal to the course length. Absent from an entry it is 0, which is
  # exactly the window every existing path already used.
  eff_delay <- if (is.null(sp$solve$effect_delay_days)) 0 else as.numeric(sp$solve$effect_delay_days)
  fixed <- if (!ref_class) stats::setNames(numeric(0), character(0))  # all parameters are per subject
  else if (eff)   # the effect model has no Emax/IC50/hill; eps is per subject
    c(kappa = sp$kappa, ke = sp$control$ke, cl_v = sp$control$c)
  else if (is.null(custom))
    c(kappa = sp$kappa, Emax = sp$pd$Emax, IC50 = sp$pd$IC50_nM, hill = sp$pd$hill, ke = sp$control$ke, cl_v = sp$control$c)
  else c(kappa = custom$kappa, Emax = custom$Emax, IC50 = custom$IC50, hill = custom$hill, ke = custom$ke, cl_v = custom$cl_v)

  metrics <- vector("list", n)
  vl_mat <- matrix(NA_real_, nrow = length(tgrid), ncol = n)
  for (start in seq(1, n, by = chunk)) {
    idx <- start:min(n, start + chunk - 1)
    progress(sprintf("Solving subjects %d–%d of %d", min(idx), max(idx), n))
    ev <- do.call(rbind, lapply(idx, function(i) {
      pr <- pk$profiles[[as.character(pars$profile[i])]]
      cf <- stats::approxfun(pr$t_day, pr$C_nM, rule = 2, yleft = 0, yright = 0)
      e <- data.frame(id = i, time = tgrid, evid = 0L, C_plasma = exposure_mult * cf(tgrid - pars$t_trt[i]))
      # effect-anchored: a 0/1 treatment-window covariate instead of a concentration.
      # covsInterpolation is "linear", so the switch ramps over one grid step (0.05-0.1 d).
      if (eff || !ref_class)
        e$trt_on <- as.numeric(tgrid >= pars$t_trt[i] + eff_delay &
                               tgrid <  pars$t_stop[i] + eff_delay)
      e
    }))
    keep_par <- if (ref_class)
      c("id", "beta", "pi_rate", "phi", "rho", "delta", "m_acq", "tau_acq",
        if (eff) "eps" else "prf")
    else c("id", sp$solve$subject_params, sp$solve$effect_param)
    pp <- pars[idx, keep_par]
    for (nm in names(fixed)) pp[[nm]] <- fixed[[nm]]
    sol <- rxode2::rxSolve(model, params = pp, events = ev, inits = hs$state0,
                           covsInterpolation = "linear", rtol = 1e-6, atol = 1e-8,
                           returnType = "data.frame")
    if (!"id" %in% names(sol)) sol$id <- idx[1]          # rxode2 drops id when solving one subject
    sol <- sol[, c("id", "time", "VLog")]
    for (i in idx) {
      s <- sol[sol$id == i, ]
      vl_mat[, i] <- s$VLog
      metrics[[i]] <- vd_metrics(s$time, s$VLog, pars$t_trt[i], pars$t_stop[i], sp)
    }
  }
  metrics <- as.data.frame(do.call(rbind, metrics))
  out_par <- if (ref_class)
    c("id", "profile", "incub", "t_trt", "t_stop", "beta", "pi_rate", "phi",
      "delta", "m_acq", "tau_acq", "prf", if (eff) "eps")
  else c("id", "profile", "incub", "t_trt", "t_stop", sp$solve$subject_params, sp$solve$effect_param)
  out <- cbind(pars[, out_par], metrics)
  if (!is.null(pk$demo)) {
    dm <- pk$demo[, intersect(c("id", "Age", "Sex"), names(pk$demo)), drop = FALSE]
    names(dm)[names(dm) == "id"] <- "profile"
    out <- merge(out, dm, by = "profile", all.x = TRUE, sort = FALSE)
    out <- out[order(out$id), ]
  }
  vq <- t(apply(vl_mat, 1, stats::quantile, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE))
  bands <- data.frame(time = tgrid, q05 = vq[, 1], q25 = vq[, 2], q50 = vq[, 3], q75 = vq[, 4], q95 = vq[, 5])
  keep <- seq_len(min(keep_traj, n))
  traj <- data.frame(id = rep(keep, each = length(tgrid)), time = rep(tgrid, length(keep)),
                     VLog = as.vector(vl_mat[, keep]))
  list(subjects = out, bands = bands, traj = traj, hyper = attr(pars, "hyper"))
}

# ---- cohort summary --------------------------------------------------------------------
vd_summary <- function(sub) {
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  data.frame(
    n = nrow(sub),
    rebound_pct = 100 * mean(sub$rebound, na.rm = TRUE),
    dV_median = q(sub$dV, .5),
    vl_eot_median = q(sub$vl_eot, .5), vl_eot_lo = q(sub$vl_eot, .25), vl_eot_hi = q(sub$vl_eot, .75),
    suppression_median = q(sub$suppression, .5),
    ttn_median = q(sub$ttn, .5),
    ttn_reached_pct = 100 * mean(is.finite(sub$ttn))
  )
}

# ---- background worker entry (callr) ---------------------------------------------------
vd_worker <- function(job) {
  dir.create(job$run_dir, recursive = TRUE, showWarnings = FALSE)
  status_file <- file.path(job$run_dir, "status.log")
  status <- function(...) cat(format(Sys.time(), "%H:%M:%S"), paste0(...), "\n", file = status_file, append = TRUE)
  tryCatch({
    s <- job$spec
    eff <- vd_is_effect_anchored(job$pd_set)
    # Two sources of exposure. A spec with no pbpk_run_dir asks for the window-only
    # path, which an effect-anchored set does not need a PBPK run for; the refusal
    # below is what stops that path being used for a set that reads concentrations.
    if (vd_spec_window_only(s)) {
      if (!eff) stop("This PD set is exposure-anchored: it reads drug concentrations, ",
                     "so it cannot be simulated without a PBPK profile.")
      status("No exposure profile: effect-anchored PD, treatment window only")
      pk <- vd_pk_window_only()
      pbpk_res <- NULL                 # the result's meta records that there was none
    } else {
      status("Loading PK from PBPK run ", basename(s$pbpk_run_dir))
      pbpk_res <- readRDS(file.path(s$pbpk_run_dir, "results.rds"))
      pk <- vd_pk_from_pbpk(pbpk_res, job$conc_unit, mw = job$mw)
    }
    trt_len <- s$trt_len_days
    mspec <- if (is.null(job$model_id) || identical(job$model_id, VD_DEFAULT_MODEL))
      VD_SPEC else vd_load_model(job$model_id)
    # the same rules the UI applies, enforced again here: a job can be started from a
    # stored spec or an older session, and must not simulate a combination that is invalid
    bad <- vd_compat_errors(vd_compat(mspec, job$pd_set, s$host))
    if (length(bad)) stop(paste(vapply(bad, `[[`, "", "text"), collapse = " "))
    status("Compiling model ", mspec$id, " (", mspec$class, ")")
    model <- vd_builder_for(mspec, if (eff) "effect" else "exposure")()
    t0 <- Sys.time()
    inc_med <- if (is.null(s$incub_median)) mspec$incubation$median else s$incub_median
    inc_var <- if (is.null(s$incub_vary)) TRUE else isTRUE(s$incub_vary)
    if (identical(s$mode, "explore")) {
      # Exploratory Analysis is built around Emax/IC50/Hill/prf, which an effect-anchored
      # set does not have. Fail loudly rather than silently simulating with NA potency.
      if (eff) stop("Exploratory Analysis does not yet support effect-anchored PD sets (",
                    job$pd_set$label, "). Use the Simulation page for this drug.")
      if (!identical(mspec$id, VD_DEFAULT_MODEL))
        stop("Exploratory Analysis varies the fitted reference model's parameters; it cannot be run ",
             "with ", mspec$label, ". Use the Simulation page for that model.")
      # Exploratory Analysis: user parameters (+ optional run with the fitted values on the same PK)
      single <- identical(s$explore_type, "single")
      prof <- if (single) vd_median_profile(pk) else NULL
      n <- if (single) 1L else s$n
      status("Simulating with your parameters")
      res <- list(custom = vd_simulate(n, NA, pk, s$day_after_onset, trt_len, seed = s$seed, model = model,
                                       incub_median = inc_med, incub_vary = inc_var && !single, custom = s$params,
                                       exposure_mult = s$exposure_mult, profile_ids = prof, progress = status))
      if (isTRUE(s$compare)) {
        status("Simulating with the fitted model for comparison")
        ref <- vd_default_custom(job$pd)
        res$reference <- vd_simulate(n, NA, pk, s$day_after_onset, trt_len, seed = s$seed, model = model,
                                     incub_median = inc_med, incub_vary = inc_var && !single, custom = ref,
                                     exposure_mult = 1, profile_ids = prof)
      }
      res$pk_profile <- prof
    } else {
      res <- vd_simulate(s$n, s$host, pk, s$day_after_onset, trt_len, draws_dir = job$draws_dir,
                         seed = s$seed, model = model, progress = status,
                         incub_median = inc_med, incub_vary = inc_var, pd = job$pd,
                         pd_set = job$pd_set, spec = mspec)
    }
    res$spec <- s
    res$meta <- list(secs = as.numeric(difftime(Sys.time(), t0, units = "secs")), finished = Sys.time(),
                     spec_version = VD_SPEC$version, pbpk_spec = pbpk_res$spec, pbpk_meta = pbpk_res$meta)
    saveRDS(res, file.path(job$run_dir, "results.rds"))
    status("DONE")
    invisible(TRUE)
  }, error = function(e) {
    status("ERROR ", conditionMessage(e))
    writeLines(conditionMessage(e), file.path(job$run_dir, "error.txt"))
    invisible(FALSE)
  })
}
