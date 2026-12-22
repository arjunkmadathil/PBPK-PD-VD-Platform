# ---------------------------------------------------------------------------
# Viral-dynamics model registry.
#
# Each model lives in models/<id>/model.json: its parameters, variability, the
# incubation distribution, the read-out rules and its provenance. The EQUATIONS
# stay in R, as builder functions keyed by the entry's "class" (see
# VD_BUILDERS in vd_engine.R) -- a model file names a class, it never carries
# executable code.
#
# The reference entry is ng_reference (Ng, Kolappurath Madathil et al.): values
# from the supplement (Tables S2, S3, S6) and the recovered treated Omega, with
# implementation choices following the published simulation scripts, which is
# what produced the published numbers. Places where the scripts differ from the
# paper text are listed in the entry's notes and shown on the Details page.
#
# VD_SPEC is the active model's specification and has exactly the shape it had
# before the registry existed, so every caller is unchanged.
# ---------------------------------------------------------------------------

VD_DEFAULT_MODEL <- "ng_reference"

.logit <- function(p) log(p / (1 - p))
.latent_centre <- function(theta, bounds) .logit((log(theta) - bounds[1]) / (bounds[2] - bounds[1]))

# models/ sits next to R/. Resolved ONCE, while this file is being sourced, from the
# file's own path: a background worker sources it by absolute path from a different
# working directory, and `ofile` is only available during the source() call itself.
.VD_MODELS_DIR <- local({
  here <- NULL
  for (i in seq_len(sys.nframe())) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) { here <- dirname(normalizePath(of, winslash = "/")); break }
  }
  hit <- NULL
  for (p in c(if (!is.null(here)) file.path(here, "..", "models"),
              file.path(getwd(), "models"))) {
    if (dir.exists(p)) { hit <- normalizePath(p, winslash = "/"); break }
  }
  hit
})

vd_models_dir <- function() {
  if (!is.null(.VD_MODELS_DIR)) return(.VD_MODELS_DIR)
  if (dir.exists("models")) return(normalizePath("models", winslash = "/"))
  stop("Cannot find the models/ folder. It sits next to R/ in the app folder.")
}

# The VD model a stored run used. Runs made before models were selectable carry no
# `model` field and used the reference entry.
spec_vd_model <- function(spec) {
  id <- spec$model
  if (is.null(id) || !nzchar(id)) VD_DEFAULT_MODEL else id
}

# An outcome run with no `pbpk_run_dir` takes its exposure from nowhere: the PD set is
# effect-anchored, so only the treatment window matters and the window comes from the
# course length. Every run made before this existed names a PBPK run, so an absent
# field is never what an old spec has.
#
# This lives here rather than in vd_engine.R because jobs.R needs it and is sourced
# without the engine in places, while the background worker sources this file too.
vd_spec_window_only <- function(spec)
  is.null(spec$pbpk_run_dir) || !nzchar(as.character(spec$pbpk_run_dir))

# The drug an outcome run is about. With a PBPK profile it is the profile's drug, which
# is where it has always come from; without one the spec names it directly.
spec_vd_drug <- function(spec) {
  if (vd_spec_window_only(spec)) {
    if (is.null(spec$drug) || !nzchar(as.character(spec$drug)))
      stop("An outcome run with no PBPK profile must name its drug.")
    return(as.character(spec$drug))
  }
  ps <- file.path(spec$pbpk_run_dir, "spec.json")
  if (!file.exists(ps)) stop("The PBPK run this outcome run used is missing: ", spec$pbpk_run_dir)
  spec_drug(jsonlite::read_json(ps))
}

vd_model_ids <- function(dir = vd_models_dir()) {
  f <- list.files(dir, pattern = "^model\\.json$", recursive = TRUE, full.names = TRUE)
  out <- basename(dirname(f))
  out[order(out != VD_DEFAULT_MODEL, out)]          # the reference model first
}

# Build a model specification from its registry entry.
vd_model_choices <- function(dir = vd_models_dir()) {
  ids <- vd_model_ids(dir)
  stats::setNames(ids, vapply(ids, function(i) {
    j <- jsonlite::read_json(file.path(dir, i, "model.json"))
    if (is.null(j$label)) i else as.character(j$label)
  }, ""))
}

vd_load_model <- function(id = VD_DEFAULT_MODEL, dir = vd_models_dir()) {
  f <- file.path(dir, id, "model.json")
  if (!file.exists(f)) stop("No VD model '", id, "' in ", dir)
  j <- jsonlite::read_json(f)
  n <- function(x) as.numeric(x)
  nv <- function(x) as.numeric(unlist(x))

  # The fitted-with-latent-mapping block belongs to the rtcl_acq class. Another
  # entry reports plain parameter values instead, in `params`.
  ref <- list()
  if (!is.null(j$control)) {
    b <- lapply(j$bounds_natural, function(x) log(nv(x)))
    ty <- c(m_acq = n(j$typical$m_acq), tau_acq = n(j$typical$tau_acq), prf = n(j$typical$prf))
    ref <- list(
      control = list(
        tBeta = n(j$control$tBeta), tPi = n(j$control$tPi), tPhi = n(j$control$tPhi),
        tRho = n(j$control$tRho), delta = n(j$control$delta),
        m_acq = n(j$control$m_acq), tau_acq = n(j$control$tau_acq),
        ke = n(j$control$ke), c = n(j$control$c)
      ),
      omega_vd_sd = c(eta.pi = n(j$omega_vd_sd$eta.pi)),
      pd = list(Emax = n(j$pd$Emax), IC50_nM = n(j$pd$IC50_nM),
                hill = n(j$pd$hill), MW = n(j$pd$MW)),
      # latent centres are recomputed, never stored, so they cannot drift from the bounds
      bounds = b,
      typical = ty,
      latent0 = c(pM = .latent_centre(ty[["m_acq"]], b$m),
                  pTau = .latent_centre(ty[["tau_acq"]], b$tau),
                  pPrf = .latent_centre(ty[["prf"]], b$prf)),
      omega_imm_var = c(eta.m = n(j$omega_imm_var$eta.m), eta.tau = n(j$omega_imm_var$eta.tau)),
      kappa = n(j$kappa)
    )
  }

  c(ref, list(
    id = j$id, label = j$label, class = j$class, pathogen = j$pathogen,
    cohort = j$cohort, setting = j$setting, evidence = j$evidence, source = j$source,
    processes = unlist(j$processes),
    pd_target = j$pd_target, pd_target_note = j$pd_target_note,
    version = j$version,

    # plain parameter values and how to feed them to the solver (non-reference classes)
    params = j$params,
    # published omegas, as SDs of log-normal variability on the natural scale;
    # absent means a fixed-effects entry, which is how the first two behave
    params_iiv = j$params_iiv,
    solve = if (is.null(j$solve)) NULL else
      list(subject_params = unlist(j$solve$subject_params),
           effect_param = j$solve$effect_param,
           effect_delay_days = j$solve$effect_delay_days),

    incubation = list(median = n(j$incubation$median), sdlog = n(j$incubation$sdlog)),
    lod = n(j$readout$lod), rebound_threshold = n(j$readout$rebound_threshold),
    ttn_need_days = n(j$readout$ttn_need_days), time_max = n(j$readout$time_max),
    # How late after symptom onset this entry's cohort was treated, and so how far the
    # Simulation page's slider may go. The reference model was fitted to outpatients
    # treated within 7 days, which is the slider's historical maximum and the default
    # here; the DisCoVeRy entries were fitted to patients hospitalised around day 9,
    # whose own published scenario the slider could not otherwise reach.
    start_max_days = if (is.null(j$readout$treatment_start_max_days)) 7 else
      n(j$readout$treatment_start_max_days),

    # patient groups and exploratory phenotypes belong to this model, not to the app
    hosts = .vd_hosts(j$hosts),
    phenotypes = .vd_phenotypes(j$phenotypes$clusters),
    pheno_iiv_sd = if (is.null(j$phenotypes$iiv_sd)) NULL else
      .vd_named_num(j$phenotypes$iiv_sd,
                    c("beta", "pi_rate", "phi", "delta", "m_acq", "tau_acq")),
    pheno_settings = if (is.null(j$phenotypes$settings)) NULL else
      list(state0 = .vd_state0(j$phenotypes$settings$state0),
           dt = n(j$phenotypes$settings$dt),
           script = j$phenotypes$settings$script),

    notes = vapply(j$notes, as.character, "")
  ))
}

.vd_named_num <- function(x, keys)
  stats::setNames(vapply(keys, function(k) as.numeric(x[[k]]), numeric(1)), keys)

# Keeps whatever state names the entry declares, in file order: a second equation
# class has different compartments (Tc, I1, I2, V, Fi), and silently dropping them
# would start the solve from zero target cells.
.vd_state0 <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  stats::setNames(vapply(x, as.numeric, numeric(1)), names(x))
}

# Host entries are built field by field, in a fixed order, so a NULL `draws`
# stays present as a NULL element (list(draws = NULL) keeps it; h$draws <- NULL drops it).
.vd_hosts <- function(hs) {
  out <- lapply(hs, function(h) list(
    label = h$label,
    type = h$type,
    draws = if (is.null(h$draws)) NULL else as.character(h$draws),
    tau_mult = as.numeric(h$tau_mult),
    state0 = .vd_state0(h$state0),
    dt = as.numeric(h$dt),
    # a group may override the entry's parameters (the DisCoVeRy model is
    # age-stratified on delta) and its variability
    params = if (is.null(h$params)) NULL else h$params,
    params_iiv = if (is.null(h$params_iiv)) NULL else h$params_iiv,
    pbpk_population = h$pbpk_population,
    script = h$script
  ))
  stats::setNames(out, vapply(hs, function(h) as.character(h$id), ""))
}

.vd_phenotypes <- function(cl) {
  if (is.null(cl) || !length(cl))                       # a model with no phenotypes
    return(data.frame(id = character(0), label = character(0), beta = numeric(0),
                      pi_rate = numeric(0), phi = numeric(0), delta = numeric(0),
                      m_acq = numeric(0), tau_acq = numeric(0), stringsAsFactors = FALSE))
  g <- function(f) vapply(cl, function(x) as.numeric(x[[f]]), numeric(1))
  data.frame(
    id      = vapply(cl, function(x) as.character(x$id), ""),
    label   = vapply(cl, function(x) as.character(x$label), ""),
    beta    = g("beta"),  pi_rate = g("pi_rate"),
    phi     = g("phi"),   delta   = g("delta"),
    m_acq   = g("m_acq"), tau_acq = g("tau_acq"),
    stringsAsFactors = FALSE
  )
}

VD_SPEC <- vd_load_model()

# ---- hosts: clinical subgroups and Owens phenotypes ----------------------------
# These belong to the ng_reference model: the Tier 1 groups are its fitted subgroups
# and the phenotypes are its Owens clusters. A literature model brings its own groups,
# or only a typical patient.
VD_HOSTS          <- VD_SPEC$hosts
VD_PHENOTYPES     <- VD_SPEC$phenotypes
VD_PHENO_IIV_SD   <- VD_SPEC$pheno_iiv_sd
VD_PHENO_SETTINGS <- VD_SPEC$pheno_settings

vd_host_choices <- function() {
  c(stats::setNames(names(VD_HOSTS), vapply(VD_HOSTS, `[[`, "", "label")),
    stats::setNames(VD_PHENOTYPES$id, paste("Phenotype", VD_PHENOTYPES$label)))
}
