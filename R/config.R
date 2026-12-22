# ---------------------------------------------------------------------------
# App configuration. Edit these values to match your installation.
# ---------------------------------------------------------------------------

APP_CONFIG <- list(
  # Simcyp engine: the Simcyp R package version must match the engine version.
  simcyp_version     = 23,
  simcyp_system_dir  = "C:\\Program Files\\Simcyp Simulator V23\\Screens\\SystemFiles",
  simcyp_pop_dir     = "C:\\Users\\Public\\Documents\\Simcyp Simulator V23\\Populations",
  # per-drug engine versions (Drug Library) use these templates; %d is the Simcyp version
  simcyp_system_dir_tpl = "C:\\Program Files\\Simcyp Simulator V%d\\Screens\\SystemFiles",
  simcyp_pop_dir_tpl    = "C:\\Users\\Public\\Documents\\Simcyp Simulator V%d\\Populations",

  # Where workspaces (.wksz) are looked for (relative to the app folder).
  workspace_dirs     = c(".", "workspaces"),

  # Where every run (spec, .db, results) is stored. Runs are cached by a hash
  # of the workspace file + all settings, so identical runs are not repeated.
  runs_dir           = "runs",

  # PBPK-PD-VD layer: stored runs and the subgroup posterior draw files
  # (Geri/DM/CCI/CKD_effect_draws.rds, relative to the app folder).
  vd_runs_dir        = "runs_vd",
  explore_runs_dir   = "runs_explore",
  draws_dir          = ".",

  # Rough engine speed for the run-time estimate (seconds per virtual subject).
  # Measured on this machine with the Paxlovid workspace: ~3.6 s/subject.
  # The app refines this from completed runs.
  sec_per_subject    = 3.6,

  # Interactive runs above this many subjects ask for confirmation.
  max_subjects_warn  = 200,

  # Concentration unit of Csys in the Simcyp output database. Simcyp's default
  # systemic concentration unit is mg/L (= ug/mL); change if your workspace
  # uses a different output unit.
  conc_unit          = "mg/L",

  # Default efficacy reference line for nirmatrelvir trough (mg/L).
  # 0.292 mg/L = 292 ng/mL, the protein-binding-adjusted in vitro EC90 commonly
  # quoted for nirmatrelvir. VERIFY against the current label / your source.
  ec90_default       = 0.292
)

# Labels used for the compounds of this workspace type
COMPOUND_LABELS <- c(
  sub_inh   = "Nirmatrelvir (with ritonavir)",
  sub_noinh = "Nirmatrelvir (no ritonavir)",
  inh       = "Ritonavir"
)
