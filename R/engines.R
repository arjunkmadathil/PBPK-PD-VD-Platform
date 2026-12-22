# ---------------------------------------------------------------------------
# PBPK engine registry.
#
# The platform's PBPK layer has always been Simcyp. This file is the seam that
# lets a second engine exist beside it without the rest of the app knowing which
# one produced a profile.
#
# The design follows the viral-dynamics model registry: an engine entry holds
# DATA ONLY -- its label, the file extension of its model files, which R packages
# it needs, and the NAME of the worker function that runs it. The worker itself is
# ordinary R in its own file, found by name. An engine entry never carries code.
#
# What makes this safe: every field an engine adds to a run spec is dropped from
# the run-id hash at its default, so naming "simcyp" explicitly hashes exactly as
# a run made before engines were selectable. The 19 stored PBPK runs and the 25
# stored outcome runs all keep reproducing; scripts/regression_engine_adapter.R
# asserts it.
#
# PBPK_DEFAULT_ENGINE and spec_engine() are deliberately in R/drugs.R, not here:
# jobs.R needs them for the hash and is sourced without this file in places, while
# this file is only needed where an engine is actually launched or displayed.
# ---------------------------------------------------------------------------

# One entry per engine.
#
#   label / short   how it is named in the UI
#   vendor          who publishes it, shown on the Details page
#   model_ext       extension of its model files (used to list them)
#   model_label     what to call one in the UI ("Workspace", "Simulation")
#   model_dirs      where to look for them, relative to the app folder
#   model_recursive whether to look in subfolders of those (Simcyp: NO, which is
#                   what list_workspaces() has always done, and what keeps the
#                   engine registry from picking up another engine's files)
#   worker_file     the R file holding the worker, relative to the app folder
#   worker_fn       the function in it, called as fn(job)
#   r_packages      R packages that must be installed for a run to be possible
#   install_note    what to tell the user when they are not
#   populations     virtual populations the engine can BUILD itself, by name. Empty
#                   or absent means it cannot: the reference engine takes its
#                   population from a file chosen on the page, so it has none here.
PBPK_ENGINES <- list(
  simcyp = list(
    id = "simcyp",
    label = "Simcyp Simulator",
    short = "Simcyp",
    vendor = "Certara",
    model_ext = "wksz",
    model_label = "Workspace",
    model_dirs = c(".", "workspaces"),
    model_recursive = FALSE,
    worker_file = "R/sim_worker.R",
    worker_fn = "simcyp_worker",
    r_packages = c("Simcyp", "RSQLite"),
    install_note = paste("The Simcyp R package must match the installed engine version and needs a",
                         "licence to simulate."),
    note = paste("The reference engine. A workspace (.wksz) is built and saved in the Simcyp",
                 "Simulator GUI; R sets the scenario through SetParameter() and reads every value",
                 "back before simulating.")
  ),
  pksim = list(
    id = "pksim",
    label = "PK-Sim (Open Systems Pharmacology)",
    short = "PK-Sim",
    vendor = "Open Systems Pharmacology",
    model_ext = "pkml",
    model_label = "Simulation (pkml)",
    model_dirs = c("pksimmodels"),
    model_recursive = TRUE,         # the exported simulations sit in per-model subfolders
    worker_file = "R/pksim_worker.R",
    worker_fn = "pksim_worker",
    r_packages = c("ospsuite", "rSharp"),
    install_note = paste("ospsuite and rSharp are not on CRAN: install the release that matches the",
                         "installed PK-Sim version from the Open-Systems-Pharmacology/OSPSuite-R",
                         "releases page."),
    # PK-Sim builds its own virtual populations from the PK-Sim database that
    # ships inside ospsuite, so this engine needs no population file. Listed here
    # as DATA, like everything else in an engine entry.
    #
    # These are ospsuite's HumanPopulation names MINUS Pregnant and Preterm, which
    # are not adult populations: both are defined by gestational age and reject the
    # adult age range this page supplies. The worker checks the chosen name against
    # ospsuite's own HumanPopulation and refuses an unknown one, so if this list
    # ever drifts from the package the run fails loudly instead of quietly
    # simulating a different population.
    populations = c("Asian_Tanaka_1996", "Japanese_Population", "European_ICRP_2002",
                    "WhiteAmerican_NHANES_1997", "BlackAmerican_NHANES_1997",
                    "MexicanAmericanWhite_NHANES_1997"),
    population_note = paste("PK-Sim generates the population itself, so the subject count, age range,",
                            "proportion female and seed on this page do reach it. The dose, interval",
                            "and study duration still come from the model file."),
    note = paste("A PK-Sim simulation is exported from the GUI as a .pkml and run through ospsuite.",
                 "Parameters are addressed by path rather than by numeric tag, and a model's",
                 "run-time patches must be declared in its drug entry: the .pkml files in this",
                 "project are deliberately NOT patched, so loading one unaltered gives the wrong",
                 "numbers.")
  )
)

pbpk_engine_ids <- function() names(PBPK_ENGINES)

pbpk_engine <- function(id = PBPK_DEFAULT_ENGINE) {
  e <- PBPK_ENGINES[[if (is.null(id) || !nzchar(id)) PBPK_DEFAULT_ENGINE else id]]
  if (is.null(e))
    stop("No PBPK engine '", id, "'. Known engines: ", paste(pbpk_engine_ids(), collapse = ", "))
  e
}

pbpk_engine_label <- function(id = PBPK_DEFAULT_ENGINE)
  tryCatch(pbpk_engine(id)$label, error = function(e) id)

# Virtual populations an engine can build itself. The reference engine returns
# none on purpose: its population comes from a .lbrz file (list_populations()),
# which is a different thing chosen in a different control.
pbpk_engine_populations <- function(id = PBPK_DEFAULT_ENGINE)
  as.character(tryCatch(pbpk_engine(id)$populations, error = function(e) NULL) %||% character())

pbpk_engine_builds_populations <- function(id = PBPK_DEFAULT_ENGINE)
  length(pbpk_engine_populations(id)) > 0L

# Is this engine runnable on this machine? Returns the reason when it is not.
#
# Deliberately NOT applied as a gate to the default engine: the Simcyp path has
# always reported a missing package or licence from inside the worker, with the
# licence hint, and Stage 1 must not change how the reference path behaves. The
# status is still computed and shown for every engine.
.pbpk_avail_cache <- new.env(parent = emptyenv())

pbpk_engine_available <- function(id = PBPK_DEFAULT_ENGINE, root = ".") {
  key <- paste0(id, "|", root)
  if (!is.null(hit <- .pbpk_avail_cache[[key]])) return(hit)
  e <- pbpk_engine(id)
  miss <- Filter(function(p) !requireNamespace(p, quietly = TRUE), e$r_packages)
  wf <- file.path(root, e$worker_file)
  out <- if (length(miss))
    list(ok = FALSE, why = sprintf("the R package%s %s %s not installed. %s",
                                   if (length(miss) > 1) "s" else "",
                                   paste(sQuote(miss), collapse = " and "),
                                   if (length(miss) > 1) "are" else "is", e$install_note))
  else if (!file.exists(wf))
    list(ok = FALSE, why = sprintf("its worker %s has not been written yet.", e$worker_file))
  else list(ok = TRUE, why = "")
  .pbpk_avail_cache[[key]] <- out
  out
}

# Choices for the engine selector: every registered engine, each labelled with
# whether it can actually run here, so an unavailable one is visible rather than
# hidden. The default engine always sorts first.
pbpk_engine_choices <- function(root = ".") {
  ids <- pbpk_engine_ids()
  ids <- ids[order(ids != PBPK_DEFAULT_ENGINE, ids)]
  stats::setNames(ids, vapply(ids, function(i) {
    e <- pbpk_engine(i)
    if (identical(i, PBPK_DEFAULT_ENGINE) || isTRUE(pbpk_engine_available(i, root)$ok)) e$label
    else paste0(e$label, " - not available")
  }, ""))
}

# Model files available to an engine, regardless of drug: the engine's own folders
# scanned for its own extension. For Simcyp this is exactly what list_workspaces()
# has always returned.
pbpk_engine_models <- function(id = PBPK_DEFAULT_ENGINE, root = ".") {
  e <- pbpk_engine(id)
  dirs <- file.path(root, e$model_dirs)
  f <- unlist(lapply(dirs[dir.exists(dirs)], list.files,
                     pattern = paste0("\\.", e$model_ext, "$"), full.names = TRUE,
                     recursive = isTRUE(e$model_recursive)))
  if (!length(f)) return(character())
  f <- normalizePath(unique(f), winslash = "/")
  stats::setNames(f, basename(f))
}
