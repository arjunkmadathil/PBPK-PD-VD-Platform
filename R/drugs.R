# ---------------------------------------------------------------------------
# Drug Library: one folder per antiviral in drugs/<id>/drug.json.
# A drug entry describes its PBPK model file(s) and engine version, which compounds
# are the antiviral and the booster, the antiviral's molecular weight, and its PD
# parameters for SARS-CoV-2. Everything drug-specific in the app reads from here.
# `workspaces` and `simcyp_version` belong to the reference engine (Simcyp); another
# engine declares its own models under the entry's `pbpk` block -- see R/engines.R.
# Self-contained (sourced by the app and by background workers).
# ---------------------------------------------------------------------------

DEFAULT_DRUG <- "paxlovid"

# ---------------------------------------------------------------------------
# PBPK engine: which simulator produced a profile.
#
# Simcyp is the reference engine and the only one the platform has ever used, so
# it is the default and an absent field means it. These two live here rather than
# in R/engines.R because jobs.R needs them for the run-id hash and is sourced
# without the engine registry in places, exactly as spec_drug() is.
#
# The engine registry itself (labels, model extensions, workers, availability) is
# in R/engines.R and is only needed where a run is launched or displayed.
# ---------------------------------------------------------------------------

PBPK_DEFAULT_ENGINE <- "simcyp"

# The engine a stored run used. Every run made before engines were selectable
# carries no `engine` field and ran on Simcyp, so that is what it resolves to.
spec_engine <- function(spec) {
  if (is.null(spec$engine) || !nzchar(as.character(spec$engine))) PBPK_DEFAULT_ENGINE
  else as.character(spec$engine)
}

# The engine model file a run used. Historically a Simcyp .wksz, and the field is
# still called `workspace` so no stored spec has to be rewritten; the path is
# engine-agnostic and is hashed by content either way.
spec_model_file <- function(spec) spec$workspace

# The engine a drug is set up for. Declared in the drug entry as
# "pbpk": { "engine": "..." }; absent means the reference engine.
drug_pbpk_engine <- function(d) {
  if (is.null(d$pbpk$engine) || !nzchar(as.character(d$pbpk$engine))) PBPK_DEFAULT_ENGINE
  else as.character(d$pbpk$engine)
}

# The model files this drug declares for a given engine, as names only (the
# engine registry resolves them to paths). For Simcyp these are its `workspaces`,
# which is where they have always been declared and are plain strings; another
# engine declares its own under "pbpk": { "<engine>": { "models": [...] } }, where
# each entry is an object whose `file` is the path.
drug_pbpk_model_names <- function(d, engine = PBPK_DEFAULT_ENGINE) {
  if (identical(engine, PBPK_DEFAULT_ENGINE)) {
    v <- d$workspaces
    return(if (is.null(v)) character() else as.character(unlist(v)))
  }
  m <- d$pbpk[[engine]]$models
  if (is.null(m) || !length(m)) return(character())
  vapply(m, function(x) as.character(x$file), "")
}

# The full declaration for one of a drug's non-Simcyp models, matched on file
# name so a moved folder does not break the lookup. This is what the worker is
# given: the compound-to-series map and the run-time patch list.
drug_pbpk_model <- function(d, file, engine = PBPK_DEFAULT_ENGINE) {
  m <- d$pbpk[[engine]]$models
  if (is.null(m) || !length(m)) return(NULL)
  hit <- which(basename(vapply(m, function(x) as.character(x$file), "")) == basename(file))
  if (!length(hit)) NULL else m[[hit[1]]]
}

# What a non-Simcyp model contributes, as contract series names. Used to say up
# front whether a run can feed the PD-VD layer, which reads "sub_inh".
drug_pbpk_model_series <- function(decl) {
  if (is.null(decl$compounds) || !length(decl$compounds)) return(character())
  vapply(decl$compounds, function(c) as.character(c$series), "")
}

load_drugs <- function(dir = "drugs") {
  f <- list.files(dir, pattern = "^drug\\.json$", recursive = TRUE, full.names = TRUE)
  out <- lapply(f, function(x) { d <- jsonlite::read_json(x); d$folder <- dirname(x); d })
  names(out) <- vapply(out, `[[`, "", "id")
  out[order(names(out) != DEFAULT_DRUG, names(out))]       # reference drug first
}

drug_get <- function(id, drugs = DRUGS) {
  if (is.null(id) || !nzchar(id) || is.null(drugs[[id]])) drugs[[DEFAULT_DRUG]] else drugs[[id]]
}

drug_choices <- function(drugs = DRUGS)
  stats::setNames(names(drugs), vapply(drugs, `[[`, "", "name"))

# ---------------------------------------------------------------------------
# PD parameter sets
#
# A drug may carry several PD parameter sets in `pd_sets`, each with its own
# provenance. Entries written before pd_sets existed have a single `pd` block;
# one set is synthesised from it, so drug_pd() returns exactly what it always
# did and stored run ids stay valid (vd_run_id_for() hashes drug_pd()).
#
# Two kinds of set, told apart by `anchor`:
#   "exposure"  concentration drives the effect: Emax, IC50, Hill, prf.
#   "effect"    a fitted fractional effect with no concentration term, so the
#               PBPK profile only defines when treatment is on (e.g. remdesivir).
# ---------------------------------------------------------------------------

PD_ANCHORS <- c("exposure", "effect")

PD_EVIDENCE_LABELS <- c(
  clinically_fitted = "Clinically fitted",
  literature        = "From the literature",
  in_vitro          = "In vitro derived",
  placeholder       = "Placeholder"
)

.pd_alt <- function(a, b) if (is.null(a)) b else a   # not `%||%`: that is base R's since 4.4
.pd_num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
.pd_chr <- function(x, default = NULL) if (is.null(x)) default else as.character(x)[1]

# Fill one raw set (as read from JSON) into a complete record.
.pd_set_norm <- function(s, d, id_fallback) {
  anchor <- .pd_chr(s$anchor, "exposure")
  if (!anchor %in% PD_ANCHORS) anchor <- "exposure"
  list(
    id        = .pd_chr(s$id, id_fallback),
    label     = .pd_chr(s$label, "Default"),
    is_default = isTRUE(s$default),
    anchor    = anchor,
    target    = .pd_chr(s$target, "production"),
    # exposure-anchored
    Emax = .pd_num(s$Emax), IC50 = .pd_num(s$IC50_nM),
    hill = .pd_num(s$hill), prf = .pd_num(s$prf),
    # effect-anchored
    epsilon           = .pd_num(s$epsilon),
    epsilon_ci        = if (is.null(s$epsilon_ci)) NULL else as.numeric(unlist(s$epsilon_ci)),
    epsilon_iiv_sd    = .pd_num(s$epsilon_iiv_sd),
    epsilon_iiv_scale = .pd_chr(s$epsilon_iiv_scale, "logit"),
    # shared
    MW = .pd_num(d$antiviral$mw_g_per_mol),
    active_moiety     = s$active_moiety,
    assay_context     = s$assay_context,
    evidence          = .pd_chr(s$evidence, if (isTRUE(d$pd_placeholder)) "placeholder" else "clinically_fitted"),
    cohort            = .pd_chr(s$cohort),
    fitted_with_model = .pd_chr(s$fitted_with_model),
    source            = .pd_chr(.pd_alt(s$source, s$prf_source))
  )
}

# All PD sets of a drug, default first.
drug_pd_sets <- function(d) {
  raw <- d$pd_sets
  if (is.null(raw) || !length(raw)) {
    # written before pd_sets existed: one set from the legacy `pd` block
    raw <- list(c(d$pd, list(id = "default", label = "Default", default = TRUE)))
  }
  out <- lapply(seq_along(raw), function(i) .pd_set_norm(raw[[i]], d, sprintf("set%d", i)))
  ids <- vapply(out, `[[`, "", "id")
  if (anyDuplicated(ids)) {                 # a duplicate id would make a set unreachable
    dup <- unique(ids[duplicated(ids)])
    warning(sprintf("Drug '%s': duplicate PD set id(s) %s; later sets renamed.",
                    d$id, paste(sQuote(dup), collapse = ", ")), call. = FALSE)
    ids <- make.unique(ids, sep = "_")
    for (i in seq_along(out)) out[[i]]$id <- ids[i]
  }
  names(out) <- ids
  if (!any(vapply(out, function(s) s$is_default, logical(1)))) out[[1]]$is_default <- TRUE
  out[order(!vapply(out, function(s) s$is_default, logical(1)))]
}

drug_pd_default_id <- function(d) drug_pd_sets(d)[[1]]$id

# One PD set by id; the default when id is NULL or unknown.
drug_pd_set <- function(d, id = NULL) {
  sets <- drug_pd_sets(d)
  if (is.null(id) || !nzchar(id) || is.null(sets[[id]])) sets[[1]] else sets[[id]]
}

drug_pd_set_choices <- function(d) {
  sets <- drug_pd_sets(d)
  stats::setNames(vapply(sets, `[[`, "", "id"), vapply(sets, `[[`, "", "label"))
}

# PD parameters in the shape the engine and the run-id hash expect.
# For a legacy drug entry this is byte-identical to what it was before pd_sets.
drug_pd <- function(d, set_id = NULL) {
  s <- drug_pd_set(d, set_id)
  list(Emax = s$Emax, IC50 = s$IC50, hill = s$hill, prf = s$prf,
       MW = s$MW, target = s$target)
}

# Which required values are missing, given the set's anchor.
drug_pd_missing <- function(d, set_id = NULL) {
  s <- drug_pd_set(d, set_id)
  need <- if (identical(s$anchor, "effect"))
    c(epsilon = "fitted effect (epsilon)", MW = "molecular weight")
  else
    c(Emax = "Emax", IC50 = "IC50", hill = "Hill coefficient",
      prf = "potency reduction factor (prf)", MW = "molecular weight")
  need[names(which(vapply(s[names(need)], is.na, logical(1))))]
}
drug_pd_ready <- function(d, set_id = NULL) length(drug_pd_missing(d, set_id)) == 0

# Plot and table labels for the three concentration series of a PBPK run
drug_labels <- function(d) {
  a <- d$antiviral$name; b <- if (is.null(d$booster)) NULL else d$booster$name
  c(sub_inh = if (is.null(b)) paste(a, "(alone)") else sprintf("%s (with %s)", a, tolower(b)),
    sub_noinh = if (is.null(b)) paste(a, "(alone)") else sprintf("%s (no %s)", a, tolower(b)),
    inh = if (is.null(b)) "Booster" else b)
}

# Engine settings for a drug's Simcyp version (paths follow the default install layout)
drug_engine_cfg <- function(d, cfg) {
  v <- as.integer(if (is.null(d$simcyp_version)) cfg$simcyp_version else d$simcyp_version)
  cfg$simcyp_version <- v
  cfg$simcyp_system_dir <- sprintf(cfg$simcyp_system_dir_tpl, v)
  cfg$simcyp_pop_dir <- sprintf(cfg$simcyp_pop_dir_tpl, v)
  cfg
}

drug_workspaces <- function(d, root = ".") {
  f <- file.path(root, unlist(d$workspaces))
  f <- f[file.exists(f)]
  stats::setNames(normalizePath(f, winslash = "/"), basename(f))
}

# The drug a stored run belongs to (runs made before the library existed are Paxlovid)
spec_drug <- function(spec) if (is.null(spec$drug) || !nzchar(spec$drug)) DEFAULT_DRUG else spec$drug

# The PD set an outcome run used. Runs made before pd_sets existed carry no
# pd_set field and used the drug's default, so that is what they resolve to.
spec_pd_set <- function(spec, d) {
  id <- spec$pd_set
  if (is.null(id) || !nzchar(id) || is.null(drug_pd_sets(d)[[id]])) drug_pd_default_id(d) else id
}

# Efficacy reference line in mg/L (the app's concentration unit) from nM
drug_ref_mgL <- function(d) {
  v <- d$efficacy_reference$value_nM; mw <- d$antiviral$mw_g_per_mol
  if (is.null(v) || is.null(mw)) NA_real_ else as.numeric(v) * as.numeric(mw) / 1e6
}
