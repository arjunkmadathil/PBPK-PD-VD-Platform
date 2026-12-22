# ---------------------------------------------------------------------------
# Integrated PBPK-PD-VD Simulation Platform for antiviral therapy.
# Shiny front end for the Simcyp Simulator (Simcyp R package) + the fitted PD-VD model.
# Drugs are described in drugs/<id>/drug.json (Drug Library); nirmatrelvir/ritonavir
# (Paxlovid) is the reference drug.
#
# Layout and style follow the COVID-19 CDSS app (studio CSS in www/cdss.css,
# navbar with wordmark and partner logos, scenario card | results, metric
# strip, tabbed result cards, dark mode). PBPK-specific additions: www/pbpk.css
#
# Run from this folder:  shiny::runApp()
# The Simcyp engine runs in a background R process per job (R/sim_worker.R).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(shiny); library(bslib); library(ggplot2) })

for (f in c("R/config.R", "R/drugs.R", "R/engines.R", "R/analysis.R", "R/compare.R", "R/vd_spec.R", "R/vd_engine.R", "R/vd_plots.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())   # Drug Library (global: helpers look it up there)
options(rxode2.cache.directory = file.path(getwd(), ".rxcache"))

# ---- v3: one engine in the interface --------------------------------------------------------
# v3 shows the reference engine and nothing else. This is an INTERFACE filter and
# the only place that decision is made. Deliberately NOT done inside
# run_history() or R/engines.R, because scripts/regression_engine_comparison.R
# calls run_history() and expects every stored run, and the engine registry has
# to keep resolving stored runs made on the other engine or their identifiers
# would stop reproducing. Nothing on disk is hidden, moved or deleted.
UI_ENGINE_IDS   <- function() PBPK_DEFAULT_ENGINE
UI_ENGINE_LABEL <- function() pbpk_engine_label(PBPK_DEFAULT_ENGINE)

# Stored PBPK runs the interface will show: run_history() labels each run with its
# engine, so the filter is on that label.
ui_pbpk_runs <- function(h) {
  if (is.null(h) || !nrow(h)) return(NULL)
  k <- h[!is.na(h$engine) & h$engine == UI_ENGINE_LABEL(), , drop = FALSE]
  if (!nrow(k)) NULL else k
}

# TRUE when an outcome run's exposure came from the engine the interface shows.
# An effect-anchored run has no PBPK profile at all and is always shown. A run
# whose stored profile cannot be read is shown rather than silently dropped.
ui_vd_run_visible <- function(run_id, cfg = APP_CONFIG) {
  sj <- file.path(vd_runs_root(cfg), run_id, "spec.json")
  if (!file.exists(sj)) return(TRUE)
  s <- tryCatch(jsonlite::read_json(sj), error = function(e) NULL)
  if (is.null(s) || vd_spec_window_only(s)) return(TRUE)
  # the stored path may be absolute and stale, so resolve by basename too
  ps <- file.path(s$pbpk_run_dir, "spec.json")
  if (!file.exists(ps)) ps <- file.path(runs_root(cfg), basename(s$pbpk_run_dir), "spec.json")
  if (!file.exists(ps)) return(TRUE)
  p <- tryCatch(jsonlite::read_json(ps), error = function(e) NULL)
  if (is.null(p)) return(TRUE)
  identical(spec_engine(p), PBPK_DEFAULT_ENGINE)
}

ui_vd_runs <- function(h, cfg = APP_CONFIG) {
  if (is.null(h) || !nrow(h)) return(NULL)
  keep <- vapply(h$run_id, ui_vd_run_visible, logical(1), cfg = cfg)
  k <- h[keep, , drop = FALSE]
  if (!nrow(k)) NULL else k
}

# Render one small figure at start-up so the first plot in the session appears without a delay.
invisible(tryCatch({
  f <- tempfile(fileext = ".png"); ragg::agg_png(f, width = 400, height = 300)
  print(ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) + ggplot2::geom_line() +
          ggplot2::labs(x = "Days", y = "Concentration") + theme_studio())
  grDevices::dev.off(); unlink(f)
}, error = function(e) NULL))

cfg <- APP_CONFIG
UNIT <- cfg$conc_unit

# ---- shared UI helpers (same conventions as the CDSS app) -----------------------
hint <- function(...) tags$p(class = "hint", ...)
num <- function(id, label, value, min = NA, max = NA, step = NA)
  numericInput(id, label, value = value, min = min, max = max, step = step)
field_group <- function(label, colour = NULL)
  tags$div(class = "field-group",
           if (!is.null(colour)) tags$span(class = "drug-dot", style = paste0("background:", colour)), label)
mode_label <- function(x) tags$span(class = "mode-label", x)
plot_downloads <- function(id) tags$div(class = "figure-downloads", tags$span("Download figure:"),
  downloadLink(paste0(id, "_png"), "PNG", class = "btn btn-sm btn-outline-secondary"),
  downloadLink(paste0(id, "_pdf"), "PDF", class = "btn btn-sm btn-outline-secondary"))

# partner logos in the navbar (shown only if the file is in www/)
LOGOS <- list(c("nus_logo.png", "National University of Singapore"), c("nhg_logo.png", "NHG Health"),
              c("ncid_logo_trim.png", "National Centre for Infectious Diseases"))
inst_badge <- tags$div(class = "inst-logos",
  lapply(Filter(function(l) file.exists(file.path("www", l[1])), LOGOS),
         function(l) tags$img(src = l[1], class = "inst-logo", alt = l[2])))

theme <- bs_theme(version = 5, preset = "shiny", primary = STUDIO$blue, secondary = "#7F8FA4", success = "#38BDA0",
                  base_font = '"Segoe UI", system-ui, sans-serif', "border-radius" = ".45rem")

pop_choices <- c("As in workspace" = "", stats::setNames(list_populations(), sub("\\.lbrz$", "", list_populations())))

# ---- page 1: simulation ---------------------------------------------------------
scenario_card <- card(class = "patient-card input-col",
  card_header("Scenario", uiOutput("engine_label", inline = TRUE)),
  card_body(
    field_group("Antiviral"),
    selectInput("drug", "Drug", choices = drug_choices(DRUGS), selected = DEFAULT_DRUG),
    uiOutput("drug_note"),
    field_group("Model"),
    # v3 surfaces one engine. The registry in R/engines.R is NOT changed: it still
    # holds both, so stored runs made on either keep resolving and the engine-adapter
    # regression suite is unaffected. With no input rendered, sel_engine() falls back
    # to PBPK_DEFAULT_ENGINE and updateSelectInput() on the absent id is a no-op.
    uiOutput("engine_note"),
    selectInput("workspace", "Workspace", choices = list_workspaces(drug = DEFAULT_DRUG)),
    uiOutput("ws_pop_note"),
    # ONE population control, driven by the engine above it. Its choices are the
    # patient groups the selected engine can actually realise (PBPK_PRESETS'
    # `engines` block), so picking PK-Sim offers PK-Sim's realisations and nothing
    # else. Simcyp keeps its raw .lbrz list underneath for a population that is not
    # one of the paper's groups; another engine has no such free-form equivalent,
    # and offering one would invite a population no outcome run could match.
    selectInput("preset", "Patient population", choices = NULL),
    uiOutput("preset_note"),
    conditionalPanel("output.engine_is_reference",
      selectInput("population", "Population file", choices = pop_choices)),

    field_group(textOutput("lab_antiviral", inline = TRUE), SERIES_COLOURS[["sub_inh"]]),
    layout_columns(col_widths = c(4, 4, 4),
      num("sub_dose", "Dose (mg)", 300, 0, NA, 50), num("sub_tau", "Every (h)", 12, 1, NA, 1),
      num("sub_ndoses", "Doses", 10, 1, NA, 1)),
    conditionalPanel("output.has_booster",
      field_group(textOutput("lab_booster", inline = TRUE), SERIES_COLOURS[["inh"]]),
      layout_columns(col_widths = c(4, 4, 4),
        num("inh_dose", "Dose (mg)", 100, 0, NA, 50), num("inh_tau", "Every (h)", 12, 1, NA, 1),
        num("inh_ndoses", "Doses", 10, 1, NA, 1))),

    field_group("Virtual trial"),
    layout_columns(col_widths = c(6, 6),
      num("n_trials", "Trials", 1, 1, 100, 1), num("n_per_trial", "Subjects / trial", 10, 1, 1000, 1)),

    field_group("Demographics and study"),
      layout_columns(col_widths = c(6, 6),
        num("age_min", "Age min (y)", 20, 0, 100), num("age_max", "Age max (y)", 64, 0, 100)),
      layout_columns(col_widths = c(6, 6),
        num("prop_female", "Prop. female", 0.5, 0, 1, 0.05), num("seed", "Seed", 1, 1, NA, 1)),
      checkboxInput("auto_duration", "Duration = last dose + 48 h", TRUE),
      num("duration", "Study duration (h)", 156, 1, NA, 1),
      textInput("label", "Run label (optional)", placeholder = "e.g. HV base case"),

    field_group("Regimen set (optional)"),
      checkboxGroupInput("regimen_set", NULL, choices = stats::setNames(names(REGIMEN_SET), REGIMEN_SET),
                         selected = character()),
      hint("Runs the scenario above, then each selected regimen as its own PBPK run, one after another. ",
           "Each one can then drive the PBPK-PD-VD outcomes."),
      actionButton("run_set", "Run base + selected regimens", icon = icon("layer-group"),
                   class = "btn-sm btn-outline-primary w-100"),

    uiOutput("estimate"),
    tags$div(class = "run-row",
      actionButton("run", "Run simulation", icon = icon("play"), class = "btn-primary"),
      actionButton("cancel", NULL, icon = icon("stop"), class = "btn-outline-secondary", title = "Cancel the running job")),
    uiOutput("job_status")))

results <- tags$div(class = "main-col",
  uiOutput("notice"),
  uiOutput("empty_state"),
  conditionalPanel("output.has_results",
    tags$div(class = "metric-strip", uiOutput("metrics", inline = TRUE)),
    navset_card_tab(id = "result_tabs", full_screen = TRUE,
      nav_panel("Concentration–time",
        tags$div(class = "plot-controls",
          checkboxGroupInput("series", NULL, inline = TRUE,
                             choices = stats::setNames(names(COMPOUND_LABELS), COMPOUND_LABELS),
                             selected = c("sub_inh", "inh")),
          checkboxInput("log_y", "Log scale", FALSE),
          checkboxInput("show_ind", "Individuals (≤50)", FALSE),
          num("ec90", paste0("Efficacy reference (", UNIT, ")"), cfg$ec90_default, 0, NA, 0.01)),
        uiOutput("xrange_ui"),
        tags$div(class = "figure-frame", tags$div(class = "figure-title", "Plasma concentration–time profiles"),
          plotOutput("conc_plot", height = "430px"),
          plot_downloads("conc_plot")),
        hint("Line: median · band: 5th–95th percentile · dashed: efficacy reference from the Drug Library (e.g. in vitro EC90) · points: observed data"),
        tags$div(class = "obs-row",
          fileInput("obs_file", NULL, accept = ".csv", buttonLabel = "Observed data…", placeholder = "CSV: Time, Conc, SD, Compound, Study"),
          downloadLink("obs_template", "Template CSV", class = "hint"))),
      nav_panel("PK summary",
        selectizeInput("pk_doses", "Dose number(s)", choices = NULL, multiple = TRUE, width = "320px"),
        tags$div(class = "table-frame", tableOutput("pk_table")),
        hint("Geometric mean (5th–95th percentile). Cmax and AUC are Simcyp's per-dose values; Ctrough is the last ",
             "simulated point before the next dose (output grid ≈0.65 h). AUC for the last dose runs to the end of the study."),
        tags$div(class = "table-actions", downloadButton("dl_pk", "Individual PK (CSV)", class = "btn-sm btn-outline-secondary"))),
      nav_panel("Population",
        layout_columns(col_widths = c(4, 8),
          tags$div(class = "table-frame", tags$div(class = "figure-title", "Virtual subjects"), tableOutput("demo_table")),
          tags$div(
            layout_columns(col_widths = c(6, 6),
              selectInput("cov", "Covariate", choices = stats::setNames(names(COVARIATE_LABELS), COVARIATE_LABELS)),
              selectInput("cov_dose", "Trough at", choices = NULL)),
            # named for the compound the run actually carries: "Antiviral trough"
            # is wrong on a booster-only run, which is now a run with a population
            tags$div(class = "figure-frame",
              tags$div(class = "figure-title", textOutput("cov_title", inline = TRUE)),
              plotOutput("cov_plot", height = "340px"),
              plot_downloads("cov_plot"))))))))

sim_page <- tags$div(class = "page-top", tags$div(class = "sim-grid", scenario_card, results))

# ---- page 2: runs -------------------------------------------------------------------
runs_page <- tags$div(class = "page-top",
  card(card_header("Stored PBPK profiles", mode_label("CACHED")),
    card_body(
      hint("Every run is stored in the 'runs' folder as a named PBPK profile (Run number, date, population, regimen, subjects). ",
           "Identical settings load the stored result instead of re-simulating."),
      tags$div(class = "table-frame", tableOutput("runs_table")),
      layout_columns(col_widths = c(6, 6),
        selectInput("load_run", "Select a PBPK profile", choices = NULL, width = "100%"),
        tags$div(class = "run-actions",
          actionButton("load_run_btn", "Load", icon = icon("folder-open"), class = "btn-sm btn-outline-primary"),
          actionButton("delete_run_btn", "Delete", icon = icon("trash"), class = "btn-sm btn-outline-danger"))))),
  card(card_header("Current run", mode_label("AS APPLIED BY THE ENGINE")),
    card_body(
      uiOutput("current_run_info"),
      tags$div(class = "table-frame", tableOutput("applied_table")),
      tags$div(class = "figure-downloads", tags$span("Download:"),
        downloadLink("dl_profiles", "Profiles (CSV)", class = "btn btn-sm btn-outline-secondary"),
        downloadLink("dl_demo", "Demographics (CSV)", class = "btn btn-sm btn-outline-secondary"),
        downloadLink("dl_spec", "Settings (JSON)", class = "btn btn-sm btn-outline-secondary")))))

# ---- page 3: model & workflow ---------------------------------------------------------
mcard <- function(title, ...) card(class = "method-card", card_header(title), card_body(...))
model_page <- tags$div(class = "page-top",
  tags$div(class = "method-grid",
    mcard("Workspace summary", tags$pre(class = "ws-summary", textOutput("ws_text"))),
    mcard("Key compound parameters", tableOutput("ws_params"),
      hint("Read from the workspace through the engine. Editing is planned for the sensitivity-analysis module.")),
    mcard("Core PBPK engines",
      tableOutput("engine_table"),
      hint("The PBPK layer is an adapter: an engine supplies plasma concentration-time profiles, ",
           "per-dose PK and demographics in one agreed shape (docs/pbpk_engine_contract.md), and ",
           "nothing downstream depends on which one produced them. Simcyp is the reference engine. ",
           "A run records its engine in its own settings; an absent field means Simcyp, which is ",
           "what every run made before engines were selectable used."),
      uiOutput("engine_detail_notes")),
    mcard("Simulation workflow",
      tags$ol(
        tags$li("The workspace (.wksz) is built and saved in the Simcyp Simulator GUI; R cannot change the model structure."),
        tags$li("For each run a separate R process calls Initialise(), SetWorkspace() and SetParameter() for the scenario settings."),
        tags$li("Every setting is read back from the engine; the run stops if the engine rejects any of them."),
        tags$li("Simulate() writes a database; profiles, per-dose PK and demographics are read with the *_DB functions."),
        tags$li("Results are stored by a hash of the workspace file and settings, so identical runs load instantly.")),
      hint("Workflow after Onasanwo et al., CPT Pharmacometrics Syst Pharmacol 2025;14:853–863.")),
    mcard("Limitations and intended use",
      tags$ul(
        tags$li("Model performance has not yet been verified against observed clinical data in this app."),
        tags$li("Concentrations are assumed to be in Simcyp's default unit (mg/L)."),
        tags$li("The EC90 line is a configurable reference value, not a validated efficacy target.")))))

# ---- page shell -------------------------------------------------------------------------
source("R/vd_ui.R", local = TRUE)
source("R/vd_explore.R", local = TRUE)
source("R/compare_ui.R", local = TRUE)
source("R/drug_library.R", local = TRUE)

ui <- page_navbar(
  title = tags$span(class = "wordmark platform-title",
                    tags$img(src = "platform_mark.svg?v=2", class = "platform-mark", alt = ""),
                    "Integrated PBPK-PD-VD Simulation Platform for Antiviral Therapy"),
  id = "page", theme = theme, window_title = "Integrated PBPK-PD-VD Simulation Platform · Antiviral therapy",
  fillable = FALSE,
  header = tagList(
    tags$head(tags$link(rel = "icon", type = "image/svg+xml", href = "platform_mark.svg?v=2"),
              tags$link(rel = "stylesheet", href = "cdss.css?v=20"),
              tags$link(rel = "stylesheet", href = "pbpk.css?v=18"),
              tags$script(src = "cdss.js?v=2")),
    tags$div(id = "connection-state", role = "status", "Connecting to local R…")),
  # top row: the two models first, then the drug entry's provenance last.
  # The drug panel keeps value = "drugs", so any nav_select("page", "drugs")
  # elsewhere still lands on it despite the new title and position.
  nav_panel("PBPK Model", value = "pbpk", icon = icon("capsules"),
    navset_underline(id = "pbpk_nav",
      nav_panel("Simulation", value = "simulate", icon = icon("chart-line"), sim_page),
      nav_panel("Runs", value = "runs", icon = icon("clock-rotate-left"), runs_page),
      nav_panel("Run comparison", value = "compare", icon = icon("code-compare"), compare_page()),
      nav_panel("Details", value = "model", icon = icon("circle-info"), model_page))),
  nav_panel("PBPK-PD-VD Model", value = "pdvd", icon = icon("virus-covid"),
    navset_underline(id = "pdvd_nav",
      nav_panel("Simulation", value = "vd_sim", icon = icon("chart-area"), vd_sim_page()),
      nav_panel("Exploratory Analysis", value = "vd_explore", icon = icon("flask"), vd_explore_page()),
      nav_panel("Runs", value = "vd_runs", icon = icon("clock-rotate-left"), vd_runs_page()),
      nav_panel("Details", value = "vd_model", icon = icon("circle-info"), vd_model_page()))),
  nav_panel("Drug details", value = "drugs", icon = icon("book-medical"), drug_library_page()),
  nav_spacer(),
  nav_item(inst_badge),
  nav_item(input_dark_mode(id = "color_mode", mode = "dark")),
  footer = tags$div(class = "workbench-footer copyright-footer",
    tags$span(sprintf("© %s National University of Singapore · NHG Health · National Centre for Infectious Diseases, Singapore. All rights reserved.",
                      format(Sys.Date(), "%Y")))))

# ---- server -------------------------------------------------------------------------------
server <- function(input, output, session) {
  rv <- reactiveValues(job = NULL, wsinfo = NULL, res = NULL, run_dir = NULL, obs = NULL,
                       history_tick = 0, queue = list())
  ec90 <-reactive(if (isTRUE(input$ec90 > 0)) input$ec90 else NA)

  busy <- reactive(!is.null(rv$job))
  observe({
    updateActionButton(session, "run", disabled = busy())
    updateActionButton(session, "cancel", disabled = !busy())
  })

  output$has_results <- reactive(!is.null(rv$res))
  outputOptions(output, "has_results", suspendWhenHidden = FALSE)

  # ---- antiviral (Drug Library) --------------------------------------------------------------
  lib_tick <- reactiveVal(0)                       # bumped when the Drug Library is edited
  sel_drug <- reactive({ lib_tick(); drug_get(input$drug) })
  # drug of the result on screen (falls back to the selected drug)
  res_drug <- reactive({ lib_tick(); if (!is.null(rv$res)) drug_get(spec_drug(rv$res$spec)) else sel_drug() })
  res_labels <- reactive(drug_labels(res_drug()))

  # ---- core PBPK engine ----------------------------------------------------------------------
  # Which simulator runs the PBPK layer. Simcyp is the default and the only engine
  # that can run today; a second engine is a worker satisfying the same results
  # contract (docs/pbpk_engine_contract.md), selected here.
  sel_engine <- reactive(input$pbpk_engine %||% PBPK_DEFAULT_ENGINE)
  engine_av <- reactive(pbpk_engine_available(sel_engine(), app_dir()))
  engine_models <- reactive({ lib_tick(); list_engine_models(sel_engine(), input$drug) })

  output$engine_label <- renderUI({
    e <- pbpk_engine(sel_engine())
    mode_label(if (identical(e$id, PBPK_DEFAULT_ENGINE))
      paste0("SIMCYP V", sel_drug()$simcyp_version) else toupper(e$short))
  })

  output$engine_note <- renderUI({
    e <- pbpk_engine(sel_engine())
    if (identical(e$id, PBPK_DEFAULT_ENGINE)) return(NULL)   # the reference engine needs no note
    av <- engine_av()
    n_dec <- length(drug_pbpk_model_names(sel_drug(), e$id))
    tagList(
      if (!isTRUE(av$ok))
        mini_note(paste0(e$label, " cannot run on this machine yet: ", av$why),
                  "warn", "triangle-exclamation"),
      if (isTRUE(av$ok) && !n_dec)
        mini_note(sprintf("%s is installed, but %s declares no %s model yet (Drug Library).",
                          e$short, sel_drug()$name, e$short), "warn", "triangle-exclamation"),
      mini_note(e$note, "info"))
  })
  output$lab_antiviral <- renderText(sel_drug()$antiviral$name)
  output$lab_booster <- renderText(if (is.null(sel_drug()$booster)) "Booster (none)" else sel_drug()$booster$name)
  output$has_booster <- reactive(!is.null(sel_drug()$booster))
  outputOptions(output, "has_booster", suspendWhenHidden = FALSE)

  output$drug_note <- renderUI({
    st <- drug_status(sel_drug())
    if (!length(st$workspaces)) return(mini_note("No workspace for this drug yet: add one in the Drug Library.", "warn", "triangle-exclamation"))
    if (!st$version_ok) return(mini_note(sprintf("Workspace saved in Simcyp V%s; re-save it in V%s before running (see Drug Library).",
                                                 st$versions[1], sel_drug()$simcyp_version), "warn", "triangle-exclamation"))
    if (!st$ready_pdvd) return(mini_note("PBPK ready · PD values still missing for PBPK-PD-VD (Drug Library).", "info"))
    if (isTRUE(sel_drug()$pd_placeholder)) return(mini_note("PD values are placeholders copied from nirmatrelvir (Drug Library).", "info"))
    NULL
  })

  observeEvent(list(input$drug, input$pbpk_engine, lib_tick()), {
    d <- sel_drug()
    e <- pbpk_engine(sel_engine())
    ws <- list_engine_models(e$id, d$id)
    updateSelectInput(session, "workspace", label = e$model_label,
                      choices = if (length(ws)) ws else
                        stats::setNames("", sprintf("No %s model for this drug", e$short)))
    pops <- list_populations(drug_engine_cfg(d, cfg))
    updateSelectInput(session, "population", choices = c("As in workspace" = "", stats::setNames(pops, sub("\\.lbrz$", "", pops))),
                      selected = isolate(input$population))
    lab <- drug_labels(d)
    if (is.null(d$booster)) lab <- lab["sub_inh"]          # antiviral alone: one concentration series
    updateCheckboxGroupInput(session, "series", choices = stats::setNames(names(lab), lab),
                             selected = union("sub_inh", intersect(isolate(input$series) %||% c("sub_inh", "inh"), names(lab))),
                             inline = TRUE)
    ref <- drug_ref_mgL(d)
    updateNumericInput(session, "ec90", value = if (is.finite(ref)) signif(ref, 3) else NA)
    # start from the drug's standard regimen (the workspace values replace it once the engine has read it)
    r <- d$standard_regimen
    if (!is.null(r)) {
      n <- as.integer(round(r$days * 24 / r$tau_h))
      updateNumericInput(session, "sub_dose", value = r$antiviral_mg); updateNumericInput(session, "sub_tau", value = r$tau_h)
      updateNumericInput(session, "sub_ndoses", value = n)
      if (!is.null(r$booster_mg)) { updateNumericInput(session, "inh_dose", value = r$booster_mg)
        updateNumericInput(session, "inh_tau", value = r$tau_h); updateNumericInput(session, "inh_ndoses", value = n) }
    }
  }, ignoreInit = TRUE)

  # ---- workspace info (read once per workspace file, then cached) ----------------
  wsinfo_dir <- function(path) file.path(runs_root(), "_wsinfo", file_md5(path))

  observeEvent(input$workspace, {
    req(input$workspace)
    d <- wsinfo_dir(input$workspace)
    f <- file.path(d, "wsinfo.rds")
    if (file.exists(f)) {
      rv$wsinfo <- readRDS(f)
    } else if (!busy() && identical(sel_engine(), PBPK_DEFAULT_ENGINE) &&
               isTRUE(drug_status(sel_drug())$version_ok)) {
      # reading a model through the engine is a Simcyp call; another engine reports
      # its own model summary through its own worker, which is Stage 2
      rv$wsinfo <- NULL
      rv$job <- start_job("info", input$workspace, d, drug = input$drug)
    } else rv$wsinfo <- NULL
  })

  # Fill inputs with the workspace's own values (keep population small).
  observeEvent(rv$wsinfo, {
    v <- rv$wsinfo$values
    upd <- function(id, x) if (!is.null(x) && is.finite(x)) updateNumericInput(session, id, value = x)
    upd("age_min", v$sim[["age_min"]]); upd("age_max", v$sim[["age_max"]])
    upd("prop_female", v$sim[["prop_female"]]); upd("seed", v$sim[["seed"]])
    # a drug with a standard regimen in the Drug Library keeps it; otherwise use the workspace's dosing
    if (is.null(isolate(sel_drug())$standard_regimen)) {
      upd("sub_dose", v$sub[["dose"]]); upd("sub_tau", v$sub[["tau"]]); upd("sub_ndoses", v$sim[["sub_ndoses"]])
      upd("inh_dose", v$inh[["dose"]]); upd("inh_tau", v$inh[["tau"]]); upd("inh_ndoses", v$sim[["inh_ndoses"]])
      upd("duration", v$sim[["duration"]])
    }
  })

  ws_population <- reactive({
    p <- grep("^Population:", rv$wsinfo$text, value = TRUE)
    if (length(p)) trimws(sub("^Population:", "", p[1])) else NA
  })

  # ---- the patient population, per engine ----------------------------------------
  # One control. Its choices are the patient groups the SELECTED engine can realise,
  # so the engine decides what populations exist rather than the page offering every
  # population and failing later. For the reference engine a group sets its .lbrz,
  # age range and dose, exactly as the paper presets always have; for an engine that
  # builds its own population it sets the population PK-Sim will generate, and the
  # subject count, sex split and seed on this page genuinely reach the engine.
  output$engine_is_reference <- reactive(identical(sel_engine(), PBPK_DEFAULT_ENGINE))
  outputOptions(output, "engine_is_reference", suspendWhenHidden = FALSE)

  # The "no group" choice means different things per engine, and says which.
  preset_none <- reactive(
    if (identical(sel_engine(), PBPK_DEFAULT_ENGINE)) c("Custom (set below)" = "")
    else c("The model file's own individual" = ""))

  observeEvent(sel_engine(), {
    ch <- c(preset_none(), pbpk_group_choices(sel_engine()))
    cur <- isolate(input$preset)
    updateSelectInput(session, "preset", choices = ch,
                      selected = if (!is.null(cur) && cur %in% ch) cur else "")
  }, ignoreInit = FALSE)

  # The chosen group, as this engine realises it, or NULL.
  sel_group <- reactive({
    if (is.null(input$preset) || !nzchar(input$preset)) return(NULL)
    pbpk_group_for_engine(input$preset, sel_engine())
  })
  # A population is built only for a non-reference engine, and only for a group.
  pop_requested <- reactive(!identical(sel_engine(), PBPK_DEFAULT_ENGINE) && !is.null(sel_group()))

  output$preset_note <- renderUI({
    g <- sel_group()
    if (is.null(g)) {
      if (identical(sel_engine(), PBPK_DEFAULT_ENGINE)) return(NULL)
      return(hint("The run is the single individual stored in the model file: it can be compared ",
                  "with a population's median, but never with its spread, and it matches no ",
                  "patient group on the outcome page."))
    }
    # Two separate things, and conflating them is how a note starts lying. The STATUS
    # says whether this realisation is accepted for the group; the NOTE says what the
    # population actually is. "The population the paper used" is reserved for a
    # realisation that IS the paper's own -- a validated realisation that is a
    # different cohort (PK-Sim's Asian_Tanaka_1996, accepted 2026-12-06) says so in
    # its note, and that note is shown whatever the status.
    is_paper_pop <- identical(as.character(g$population),
                              as.character(PBPK_PRESETS[[g$key]]$population))
    status <- if (!identical(g$status, "validated"))
      paste("A STAND-IN, not the population the paper used:", g$note %||% "")
    else if (is_paper_pop) paste("The population the paper used for this group.", g$note %||% "")
    else paste("Accepted for this group, and not the population the paper used:", g$note %||% "")
    extra <- if (pop_requested())
      sprintf(" %s builds it: %s subjects, age %g-%g y, %g%% female, seed %s.",
              pbpk_engine(sel_engine())$short, format(as.integer(n_subjects()), big.mark = ","),
              g$age[1], g$age[2], (input$prop_female %||% 0.5) * 100, input$seed %||% "?")
      else ""
    hint(status, extra)
  })

  output$ws_pop_note <- renderUI({
    if (!identical(sel_engine(), PBPK_DEFAULT_ENGINE)) return(NULL)   # the engine note explains why
    if (is.null(rv$wsinfo) && !isTRUE(drug_status(sel_drug())$version_ok)) return(NULL)   # the drug note explains why
    if (is.null(rv$wsinfo)) return(tags$div(class = "group-chip", "Reading workspace through the engine…"))
    v <- rv$wsinfo$values$sim
    tags$div(class = "group-chip", "Workspace population: ", tags$strong(ws_population()),
             sprintf(" · %s subjects", format(v[["n_total"]], big.mark = ",")))
  })

  # ---- study duration -------------------------------------------------------------------
  auto_duration <- reactive({
    req(input$sub_tau, input$sub_ndoses, input$inh_tau, input$inh_ndoses)
    max((input$sub_ndoses - 1) * input$sub_tau, (input$inh_ndoses - 1) * input$inh_tau) + 48
  })
  observe({
    if (isTRUE(input$auto_duration)) updateNumericInput(session, "duration", value = auto_duration())
  })

  # ---- run spec ---------------------------------------------------------------------------
  spec <- reactive({
    s <- list(
      workspace = unname(input$workspace), population_file = input$population, label = input$label,
      n_trials = as.integer(input$n_trials), n_per_trial = as.integer(input$n_per_trial),
      seed = as.integer(input$seed), age_min = input$age_min, age_max = input$age_max,
      prop_female = input$prop_female,
      sub_dose = input$sub_dose, sub_tau = input$sub_tau, sub_ndoses = as.integer(input$sub_ndoses),
      inh_dose = input$inh_dose, inh_tau = input$inh_tau, inh_ndoses = as.integer(input$inh_ndoses),
      duration = input$duration,
      drug = if (is.null(input$drug)) DEFAULT_DRUG else input$drug
    )
    if (is.null(drug_get(s$drug)$booster)) s$no_booster <- TRUE   # only added when true, so booster drugs keep their run ids
    # Added only for a non-reference engine, so a Simcyp spec.json is exactly what it
    # has always been and its run id cannot move. An absent field means Simcyp.
    if (!identical(sel_engine(), PBPK_DEFAULT_ENGINE)) {
      # A PK-Sim .pkml carries its own protocol and its own individual: the dose,
      # interval, duration and population controls on this page do not reach it.
      # So they are left OUT of the spec rather than stored and ignored -- otherwise
      # nudging a control the engine never reads would mint a new run id for a
      # byte-identical result, and the page would imply control it does not have.
      s <- list(workspace = unname(input$workspace), label = input$label,
                drug = s$drug, engine = sel_engine())
      # The one exception, and the reason it is an exception: a virtual population
      # is built by the engine, so these five settings DO reach it. Added only when
      # a population is asked for, so a run made without one hashes exactly as it
      # did before populations existed and its stored result still loads.
      # The age range comes from the GROUP, not from the Demographics controls: the
      # group is what the outcome layer matches on, so a population drawn over a
      # different age range would claim to be that group and not be it.
      if (pop_requested()) {
        g <- sel_group()
        s$pop <- list(population = as.character(g$population),
                      n = as.integer(n_subjects()),
                      age_min = g$age[1], age_max = g$age[2],
                      prop_female = input$prop_female, seed = as.integer(input$seed))
      }
    }
    s
  })

  validate_spec <- function(s) {
    eng <- pbpk_engine(spec_engine(s))
    # A non-reference engine is checked first and on its own terms: its spec
    # deliberately carries none of the Simcyp numeric settings, so the checks
    # below would all fail on absent fields.
    if (!identical(eng$id, PBPK_DEFAULT_ENGINE)) {
      msgs <- c()
      d <- drug_get(s$drug)
      av <- pbpk_engine_available(eng$id, app_dir())
      if (!isTRUE(av$ok)) msgs <- c(msgs, paste0(eng$label, " cannot run here: ", av$why))
      if (!length(drug_pbpk_model_names(d, eng$id)))
        msgs <- c(msgs, sprintf("%s declares no %s model (Drug Library).", d$name, eng$short))
      else if (!nzchar(s$workspace %||% ""))
        msgs <- c(msgs, sprintf("Choose a %s first.", tolower(eng$model_label)))
      else if (is.null(drug_pbpk_model(d, s$workspace, eng$id)))
        # the worker refuses an undeclared model; say so here instead
        msgs <- c(msgs, sprintf("%s is not declared for %s in the Drug Library, so its run-time patches are unknown.",
                                basename(s$workspace), d$name))
      # The population settings are the only numeric ones such a spec carries, so
      # they are the only ones worth checking -- and they are worth checking here
      # rather than in the worker, where a bad age range costs a background job.
      # [["pop"]] throughout, never $pop: `$` partial-matches on a list and a spec
      # carrying `population_file` would answer to it with a file name.
      if (!is.null(s[["pop"]])) {
        p <- s[["pop"]]
        pops <- pbpk_engine_populations(eng$id)
        if (!length(pops))
          msgs <- c(msgs, sprintf("%s cannot build virtual populations.", eng$short))
        else if (!as.character(p$population %||% "") %in% pops)
          msgs <- c(msgs, sprintf("'%s' is not one of %s's populations.",
                                  p$population %||% "", eng$short))
        if (!isTRUE(is.finite(p$n)) || p$n < 1L)
          msgs <- c(msgs, "A virtual population needs at least one subject.")
        if (!isTRUE(is.finite(p$age_min)) || !isTRUE(is.finite(p$age_max)))
          msgs <- c(msgs, "Fill in the age range for the virtual population.")
        else if (p$age_min > p$age_max) msgs <- c(msgs, "Age min is above age max.")
        if (!isTRUE(is.finite(p$prop_female)) || p$prop_female < 0 || p$prop_female > 1)
          msgs <- c(msgs, "Proportion female must be 0–1.")
        if (!isTRUE(is.finite(p$seed))) msgs <- c(msgs, "A virtual population needs a seed.")
      }
      return(msgs)
    }
    req_fields <- c("n_trials", "n_per_trial", "seed", "sub_dose", "sub_tau", "sub_ndoses",
                    "inh_dose", "inh_tau", "inh_ndoses", "duration", "age_min", "age_max", "prop_female")
    if (any(vapply(s[req_fields], function(x) is.null(x) || length(x) == 0 || is.na(x), logical(1))))
      return("Fill in all numeric settings.")
    msgs <- c()
    st <- drug_status(drug_get(s$drug))
    if (!nzchar(s$workspace %||% "")) msgs <- c(msgs, "This drug has no workspace yet (Drug Library).")
    else if (!st$version_ok) msgs <- c(msgs, sprintf("The workspace must be re-saved in Simcyp V%s first (Drug Library).", drug_get(s$drug)$simcyp_version))
    if (s$age_min > s$age_max) msgs <- c(msgs, "Age min is above age max.")
    if (s$prop_female < 0 || s$prop_female > 1) msgs <- c(msgs, "Proportion female must be 0–1.")
    last_dose <- max((s$sub_ndoses - 1) * s$sub_tau, (s$inh_ndoses - 1) * s$inh_tau)
    if (s$duration <= last_dose) msgs <- c(msgs, "Study duration ends before the last dose.")
    msgs
  }

  n_subjects <- reactive(as.numeric(input$n_trials) * as.numeric(input$n_per_trial))
  sec_per_sub <- reactive({ rv$history_tick; calibrated_sec_per_subject() })

  output$estimate <- renderUI({
    cached <- function() {
      s <- tryCatch(spec(), error = function(e) NULL)
      !is.null(s) && file.exists(file.path(runs_root(), run_id_for(s), "results.rds"))
    }
    stored <- if (cached()) tags$span(class = "cached", icon("check"),
                                      " Stored result available – loads instantly.") else NULL
    # A non-reference engine runs the individual and the protocol stored in its
    # model file, so a subject count estimated from this page would be fiction.
    if (!identical(sel_engine(), PBPK_DEFAULT_ENGINE)) {
      d <- drug_get(input$drug)
      decl <- drug_pbpk_model(d, unname(input$workspace) %||% "", sel_engine())
      mdl <- if (is.null(decl)) NULL else (decl$label %||% basename(as.character(decl$file)))
      return(tags$div(class = "run-estimate",
        if (pop_requested())
          sprintf("%s%s subjects, built as a %s population before the model runs. The dose, interval and duration still come from the model file.",
                  if (is.null(mdl)) "" else paste0(mdl, ". "),
                  format(as.integer(n_subjects()), big.mark = ","), sel_group()$population)
        else if (is.null(mdl)) "The model file carries its own protocol and individual."
        else sprintf("%s. The model file carries its own protocol and individual.", mdl),
        stored))
    }
    n <- n_subjects()
    req(is.finite(n))
    tags$div(class = "run-estimate",
      sprintf("%s subjects ≈ %s of engine time.", format(as.integer(n), big.mark = ","),
              format_secs(n * sec_per_sub())),
      stored)
  })

  launch_run <- function(s = spec()) {
    rv$job <- start_job("simulate", s$workspace, file.path(runs_root(), run_id_for(s)), s)
  }

  # ---- choosing a patient group ----
  # The group sets the age range and the sex split on both engines, because both
  # draw a population from them. Only the reference engine gets the .lbrz and the
  # paper's dose: another engine's dose lives in its model file, and writing it into
  # a control the engine never reads would imply control the page does not have.
  observeEvent(input$preset, {
    req(nzchar(input$preset))
    g <- pbpk_group_for_engine(input$preset, sel_engine())
    req(!is.null(g))
    updateNumericInput(session, "age_min", value = g$age[1])
    updateNumericInput(session, "age_max", value = g$age[2])
    updateNumericInput(session, "prop_female", value = 0.5)
    pop <- sub("\\.lbrz$", "", g$population)
    if (identical(sel_engine(), PBPK_DEFAULT_ENGINE)) {
      updateSelectInput(session, "population", selected = g$population)
      # paper doses are for nirmatrelvir; other drugs keep their own standard dose
      d <- sel_drug()
      dose <- if (identical(d$id, DEFAULT_DRUG)) g$sub_dose else (d$standard_regimen$antiviral_mg %||% isolate(input$sub_dose))
      updateNumericInput(session, "sub_dose", value = dose)
      showNotification(sprintf("Patient group applied: %s, ages %d–%d, %s %g mg.", pop,
                               g$age[1], g$age[2], tolower(d$antiviral$name), dose), type = "message")
    } else {
      showNotification(sprintf("Patient group applied: %s will build %s, ages %d–%d.%s",
                               pbpk_engine(sel_engine())$short, pop, g$age[1], g$age[2],
                               if (identical(g$status, "validated")) ""
                               else " This is a stand-in for the paper's population, not the same cohort."),
                       type = "message")
    }
  }, ignoreInit = TRUE)

  # ---- regimen-set queue: base scenario + selected regimens, run one after another ----
  observeEvent(input$run_set, {
    base <- spec()
    msgs <- validate_spec(base)
    if (length(msgs)) { showNotification(paste(msgs, collapse = " "), type = "error"); return() }
    specs <- c(list(base), lapply(input$regimen_set, function(code) derive_regimen(base, code)))
    todo <- Filter(function(s) !file.exists(file.path(runs_root(), run_id_for(s), "results.rds")), specs)
    if (!length(todo)) { showNotification("All runs in this set are already stored.", type = "message"); return() }
    est <- length(todo) * n_subjects() * sec_per_sub()
    showNotification(sprintf("Queued %d PBPK run%s (%d already stored) · about %s in total.", length(todo),
                             if (length(todo) > 1) "s" else "", length(specs) - length(todo), format_secs(est)),
                     type = "message", duration = 8)
    rv$queue <- todo[-1]
    launch_run(todo[[1]])
  })

  load_result <- function(run_dir) {
    rv$res <- readRDS(file.path(run_dir, "results.rds"))
    rv$run_dir <- run_dir
  }

  observeEvent(input$run, {
    s <- spec()
    msgs <- validate_spec(s)
    if (length(msgs)) {
      showNotification(paste(msgs, collapse = " "), type = "error")
      return()
    }
    d <- file.path(runs_root(), run_id_for(s))
    if (file.exists(file.path(d, "results.rds"))) {
      load_result(d)
      showNotification("Loaded stored result for identical settings.", type = "message")
      return()
    }
    if (n_subjects() > cfg$max_subjects_warn) {
      showModal(modalDialog(
        title = "Large simulation",
        sprintf("%s subjects will take about %s. The app stays usable while it runs.",
                format(as.integer(n_subjects()), big.mark = ","), format_secs(n_subjects() * sec_per_sub())),
        footer = tagList(modalButton("Cancel"), actionButton("confirm_run", "Run anyway", class = "btn-warning"))
      ))
      return()
    }
    launch_run()
  })
  observeEvent(input$confirm_run, { removeModal(); launch_run() })

  observeEvent(input$cancel, {
    req(rv$job)
    rv$job$proc$kill()
    writeLines("Cancelled by user", file.path(rv$job$run_dir, "error.txt"))
    showNotification(if (length(rv$queue)) sprintf("Simulation cancelled; %d queued run(s) dropped.", length(rv$queue))
                     else "Simulation cancelled.", type = "warning")
    rv$job <- NULL
    rv$queue <- list()
  })

  # ---- job polling -------------------------------------------------------------------------
  job_msg <- reactiveVal(NULL)
  observe({
    req(rv$job)
    invalidateLater(1000)
    j <- isolate(rv$job)
    st <- job_state(j)
    if (st$state == "running") {
      job_msg(sub("^\\d{2}:\\d{2}:\\d{2} ", "", st$msg))
      return()
    }
    rv$job <- NULL
    job_msg(NULL)
    if (st$state == "error") {
      showNotification(paste("Simcyp job failed:", st$msg,
                             if (length(rv$queue)) sprintf("(%d queued run(s) dropped)", length(rv$queue)) else ""),
                       type = "error", duration = NULL)
      rv$queue <- list()
      return()
    }
    if (j$type == "info") {
      rv$wsinfo <- readRDS(file.path(j$run_dir, "wsinfo.rds"))
    } else {
      load_result(j$run_dir)
      record_timing(rv$res, j$run_dir)
      rv$history_tick <- rv$history_tick + 1
      showNotification(sprintf("Simulation finished (%d subjects, %s).",
                               rv$res$meta$n_sub, format_secs(rv$res$meta$sim_secs)), type = "message")
      if (length(rv$queue)) {
        nxt <- rv$queue[[1]]; rv$queue <- rv$queue[-1]
        launch_run(nxt)
        showNotification(sprintf("Starting queued run: %s (%d more after this).", nxt$label, length(rv$queue)),
                         type = "message")
      } else {
        nav_select("page", "pbpk"); nav_select("pbpk_nav", "simulate")
        nav_select("result_tabs", "Concentration–time")
      }
    }
  })

  output$job_status <- renderUI({
    j <- rv$job
    if (is.null(j)) return(NULL)
    invalidateLater(1000)
    el <- as.numeric(difftime(Sys.time(), j$started, units = "secs"))
    what <- if (j$type == "info") "Reading workspace" else "Simulating"
    # No progress bar without a subject count to scale it by: a non-Simcyp spec
    # has none, because its model file holds its own individual. length() first,
    # since a missing field gives numeric(0) and `&&` on that is an error.
    est <- if (identical(j$type, "simulate") && length(j$spec$n_trials) && length(j$spec$n_per_trial))
      j$spec$n_trials * j$spec$n_per_trial * sec_per_sub() else NA_real_
    pct <- if (length(est) == 1L && is.finite(est) && est > 0) min(99, 100 * el / est) else NA
    tags$div(class = "job-box",
      tags$div(class = "job-title", what, sprintf(" · %s elapsed", format_secs(el)),
               if (length(rv$queue)) sprintf(" · %d queued", length(rv$queue))),
      if (!is.null(j$spec$label) && nzchar(j$spec$label)) tags$div(class = "job-msg", j$spec$label),
      if (!is.na(pct)) tags$div(class = "progress",
        tags$div(class = "progress-bar progress-bar-striped progress-bar-animated", style = sprintf("width:%.0f%%", pct))),
      tags$div(class = "job-msg", job_msg()))
  })

  # ---- results views -----------------------------------------------------------------------
  pk_ind <- reactive({
    req(rv$res)
    s <- rv$res$spec
    # A Simcyp spec states the dosing interval. A PK-Sim spec does not, because the
    # protocol lives in the model file, so read the interval back off the run itself.
    tau_of <- function(v, series) {
      if (!is.null(v) && length(v) == 1 && is.finite(suppressWarnings(as.numeric(v))))
        return(as.numeric(v))
      d <- rv$res$pk[rv$res$pk$series == series & rv$res$pk$Dose > 0, ]
      if (nrow(d)) stats::median(d$EndTime - d$StartTime) else NA_real_
    }
    pk_individual(rv$res, tau_of(s$sub_tau, "sub_inh"), tau_of(s$inh_tau, "inh"),
                  labels = res_labels())
  })

  # The series the dose grid and the headline numbers are read from: the antiviral
  # where there is one, otherwise whatever the run carries (see pk_dose_series()).
  res_series <- reactive({ req(rv$res); pk_dose_series(rv$res) })

  # Dose used for steady-state headline numbers: the last dose followed by another dose.
  ss_dose <- reactive({
    doses <- sort(unique(rv$res$pk$Dose[rv$res$pk$Dose > 0 & rv$res$pk$series == res_series()]))
    if (!length(doses)) return(1)
    max(1, max(doses) - 1)
  })

  output$empty_state <- renderUI({
    if (!is.null(rv$res)) return(NULL)
    card(class = "empty-state", card_body(
      tags$h3("No simulation loaded yet"),
      tags$p("Set the scenario on the left and select Run simulation, or load a stored run from the Runs page.")))
  })

  output$notice <- renderUI({
    msgs <- c()
    if (!is.null(rv$wsinfo) && !is.na(ws_population()) && grepl("_HV_", basename(input$workspace)) &&
        !grepl("Healthy", ws_population()) && !nzchar(input$population))
      msgs <- c(msgs, sprintf("The workspace name suggests healthy volunteers, but its population is %s. Choose a population on the left to override it.",
                              ws_population()))
    if (!is.null(rv$res) && !identical(normalizePath(rv$res$spec$workspace, mustWork = FALSE),
                                       normalizePath(input$workspace, mustWork = FALSE)))
      msgs <- c(msgs, "The results shown come from a different workspace than the one selected.")
    # A run with no antiviral series cannot drive the PD-VD layer, which reads
    # "sub_inh". Said here, on the page showing the profile, rather than leaving
    # the Outcome page to fail when the run is chosen there.
    if (!is.null(rv$res) && !"sub_inh" %in% unique(rv$res$profiles$series)) {
      e <- pbpk_engine_label(spec_engine(rv$res$spec))
      msgs <- c(msgs, sprintf(paste("This %s run carries no antiviral exposure series (only %s), so it can be",
                                    "viewed here but cannot drive an outcome simulation."),
                              e, paste(unique(rv$res$profiles$series), collapse = ", ")))
    }
    if (length(msgs)) tags$div(class = "notice", lapply(msgs, tags$p))
  })

  output$metrics <- renderUI({
    req(rv$res)
    pk <- pk_ind()
    d <- ss_dose()
    hs <- res_series()
    nmv <- pk[pk$series == hs & pk$Dose == d, ]
    rtv <- pk[pk$series == "inh" & pk$Dose == d, ]
    e <- ec90()
    dr <- res_drug()
    # Normally the antiviral. A booster-only run (a PK-Sim model of ritonavir
    # alone) has no antiviral series, so the headline names the compound it does
    # have and the efficacy-reference tile is dropped: comparing a booster trough
    # against the antiviral's EC90 would be a meaningless number, not a blank one.
    av <- if (identical(hs, "inh")) (dr$booster$name %||% "Booster") else dr$antiviral$name
    antiviral_run <- !identical(hs, "inh")
    ref_lab <- dr$efficacy_reference$label %||% "reference"
    tagList(
      tags$div(class = "metric-primary", tags$span(class = "metric-label", sprintf("%s Ctrough · dose %d", av, d)),
               tags$div(class = "metric-value", sprintf("%.2f %s", geomean(nmv$Ctrough), UNIT)),
               tags$div(class = "metric-sub", "geometric mean")),
      if (antiviral_run) tags$div(tags$span(class = "metric-label", "Trough ≥ efficacy reference"),
               tags$div(class = "metric-value", if (is.na(e)) "–" else sprintf("%.0f%%", 100 * mean(nmv$Ctrough >= e, na.rm = TRUE))),
               tags$div(class = "metric-sub", if (is.na(e)) "no reference in the Drug Library" else sprintf("%s %g %s", ref_lab, signif(e, 3), UNIT))),
      tags$div(tags$span(class = "metric-label", sprintf("%s Cmax · dose %d", av, d)),
               tags$div(class = "metric-value", sprintf("%.2f %s", geomean(nmv$Cmax), UNIT)),
               tags$div(class = "metric-sub", if (antiviral_run && nrow(rtv)) sprintf("%s Cmax %.2f %s", tolower(dr$booster$name %||% "booster"), geomean(rtv$Cmax), UNIT) else "")),
      tags$div(tags$span(class = "metric-label", "Virtual subjects"),
               tags$div(class = "metric-value", format(rv$res$meta$n_sub, big.mark = ",")),
               tags$div(class = "metric-sub", sprintf("%s engine time", format_secs(rv$res$meta$sim_secs)))))
  })

  observeEvent(rv$res, {
    doses <- sort(unique(rv$res$pk$Dose[rv$res$pk$Dose > 0 & rv$res$pk$series == res_series()]))
    updateSelectizeInput(session, "pk_doses", choices = doses, selected = unique(c(1, ss_dose())))
    updateSelectInput(session, "cov_dose", choices = stats::setNames(doses, paste("Dose", doses)), selected = ss_dose())
    # Only the covariates this run actually reports. A Simcyp run carries all six;
    # a PK-Sim virtual population carries the ones PK-Sim defines and has no serum
    # creatinine; a PK-Sim run with no population carries none at all. Offering a
    # covariate the run does not have produced an error rather than an empty plot.
    have <- intersect(names(COVARIATE_LABELS), names(rv$res$demo))
    cur <- isolate(input$cov)
    updateSelectInput(session, "cov", choices = stats::setNames(have, unname(COVARIATE_LABELS[have])),
                      selected = if (!is.null(cur) && cur %in% have) cur else have[1])
  })

  output$xrange_ui <- renderUI({
    req(rv$res)
    mx <- ceiling(max(rv$res$profiles$time))
    sliderInput("xrange", "Time window (h)", min = 0, max = mx, value = c(0, mx), step = 1, width = "100%")
  })

  observeEvent(input$obs_file, {
    rv$obs <- tryCatch(read_observed(input$obs_file$datapath), error = function(e) {
      showNotification(conditionMessage(e), type = "error")
      NULL
    })
  })

  conc_plot_obj <- reactive({
    validate(need(rv$res, "Run a simulation (or load one from the Runs page) to see profiles."))
    validate(need(length(input$series) > 0, "Select at least one compound."))
    plot_profiles(rv$res, input$series, log_y = input$log_y, show_ind = input$show_ind,
                  ec90 = ec90(), obs = rv$obs, unit = UNIT, xlim = input$xrange, labels = res_labels(),
                  ref_label = res_drug()$efficacy_reference$label %||% "reference")
  })
  output$conc_plot <- renderPlot(conc_plot_obj(), res = 96, bg = "transparent")

  output$cov_title <- renderText({
    if (is.null(rv$res)) return("Trough vs covariate")
    paste0(res_labels()[[res_series()]] %||% "Trough", " trough vs covariate")
  })

  cov_plot_obj <- reactive({
    validate(need(rv$res, "No results yet."))
    validate(need(length(intersect(names(COVARIATE_LABELS), names(rv$res$demo))),
                  "This run reports no demographics, so there is nothing to plot against."))
    req(input$cov_dose, input$cov %in% names(rv$res$demo))
    s <- res_series()
    plot_ctrough_covariate(pk_ind(), rv$res$demo, as.integer(input$cov_dose), input$cov,
                           # the efficacy reference is the antiviral's; against a
                           # booster trough it would compare the wrong compounds
                           ec90 = if (identical(s, "sub_inh")) ec90() else NA,
                           unit = UNIT,
                           drug_name = res_labels()[[s]] %||% res_drug()$antiviral$name,
                           series = s)
  })
  output$cov_plot <- renderPlot(cov_plot_obj(), res = 96, bg = "transparent")

  # figure downloads (white background so they read well outside the app)
  fig_download <- function(id, plot_fn, ext, w = 10, h = 5.5) downloadHandler(
    filename = function() sprintf("%s_%s.%s", id, basename(rv$run_dir), ext),
    content = function(file) {
      g <- plot_fn() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
      if (ext == "png") ggplot2::ggsave(file, g, width = w, height = h, dpi = 200, device = ragg::agg_png)
      else ggplot2::ggsave(file, g, width = w, height = h, device = grDevices::cairo_pdf)
    })
  output$conc_plot_png <- fig_download("conc_plot", conc_plot_obj, "png")
  output$conc_plot_pdf <- fig_download("conc_plot", conc_plot_obj, "pdf")
  output$cov_plot_png <- fig_download("cov_plot", cov_plot_obj, "png", 7, 5)
  output$cov_plot_pdf <- fig_download("cov_plot", cov_plot_obj, "pdf", 7, 5)

  output$obs_template <- downloadHandler(
    filename = "observed_template.csv",
    content = function(file) writeLines("Time,Conc,SD,Compound,Study", file)
  )

  output$pk_table <- renderTable({
    validate(need(rv$res, "No results yet."))
    req(input$pk_doses)
    pk_summary(pk_ind(), as.integer(input$pk_doses), UNIT, ec90())
  }, hover = TRUE, spacing = "s", width = "100%")

  output$dl_pk <- downloadHandler(
    filename = function() paste0("pk_individual_", basename(rv$run_dir), ".csv"),
    content = function(file) utils::write.csv(pk_ind(), file, row.names = FALSE)
  )

  output$demo_table <- renderTable({
    validate(need(rv$res, "No results yet."))
    d <- rv$res$demo
    num_cols <- intersect(c("Age", "BW", "HT", "GFR", "SerumCreatinine"), names(d))
    out <- data.frame(
      Variable = unname(COVARIATE_LABELS[num_cols]),
      Median = vapply(num_cols, function(v) sprintf("%.1f", stats::median(d[[v]])), ""),
      Range = vapply(num_cols, function(v) sprintf("%.1f–%.1f", min(d[[v]]), max(d[[v]])), "")
    )
    if ("Sex" %in% names(d)) out <- rbind(out, data.frame(Variable = "Female", Median = sprintf("%d of %d", sum(d$Sex == "F"), nrow(d)), Range = ""))
    out
  }, hover = TRUE, spacing = "s", width = "100%")

  # ---- model page ---------------------------------------------------------------------------
  output$ws_text <- renderText({
    validate(need(rv$wsinfo, "Reading workspace…"))
    paste(rv$wsinfo$text, collapse = "\n")
  })

  output$engine_table <- renderTable({
    ids <- UI_ENGINE_IDS()   # v3 lists the engine the interface offers, not the whole registry
    data.frame(
      Engine = vapply(ids, function(i) pbpk_engine(i)$label, ""),
      Publisher = vapply(ids, function(i) pbpk_engine(i)$vendor, ""),
      `Model file` = vapply(ids, function(i) paste0(".", pbpk_engine(i)$model_ext), ""),
      Status = vapply(ids, function(i) {
        av <- pbpk_engine_available(i, app_dir())
        if (isTRUE(av$ok)) "Available" else "Not available"
      }, ""),
      `Models found` = vapply(ids, function(i) as.character(length(pbpk_engine_models(i, app_dir()))), ""),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }, hover = TRUE, spacing = "s", width = "100%")

  output$engine_detail_notes <- renderUI({
    tagList(lapply(UI_ENGINE_IDS(), function(i) {
      e <- pbpk_engine(i); av <- pbpk_engine_available(i, app_dir())
      tags$div(class = "group-chip-block",
        mini_note(paste0(e$label, ": ", e$note), "info"),
        if (!isTRUE(av$ok)) mini_note(paste0("Not available here - ", av$why), "warn", "triangle-exclamation"))
    }))
  })

  output$ws_params <- renderTable({
    req(rv$wsinfo)
    v <- rv$wsinfo$values
    lab <- c(dose = "Dose (mg)", tau = "Dosing interval (h)", fu = "fu (plasma)", bp = "Blood:plasma",
             logp = "LogP", ka = "ka (1/h)", fa = "fa", clr = "CLR (L/h)")
    fmt <- function(x) format(signif(x, 4), drop0trailing = TRUE, scientific = FALSE, trim = TRUE)
    d <- sel_drug()
    out <- data.frame(Parameter = lab[names(v$sub)], A = vapply(v$sub, fmt, ""), B = vapply(v$inh[names(v$sub)], fmt, ""))
    names(out)[2:3] <- c(d$antiviral$name, d$booster$name %||% "Inhibitor 1")
    out
  }, hover = TRUE, spacing = "s", width = "100%")

  # ---- runs page -----------------------------------------------------------------------------
  history <- reactive({ rv$history_tick; rv$res; ui_pbpk_runs(run_history()) })

  output$runs_table <- renderTable({
    h <- history()
    validate(need(!is.null(h), "No stored runs yet."))
    cols <- c("name", "finished", "label", "population", "subjects", "NMV", "RTV")
    # the engine column appears only once there is more than one to tell apart
    if (length(unique(h$engine)) > 1) cols <- append(cols, "engine", after = 2)
    h <- h[, cols]
    # a run whose spec states no subject count (another engine's model file holds
    # its own individual) reads better blank than as the literal "NA"
    h$subjects <- ifelse(is.na(h$subjects), "", format(h$subjects))
    h
  }, hover = TRUE, spacing = "s", width = "100%")

  observe({
    h <- history()
    if (is.null(h)) { updateSelectInput(session, "load_run", choices = character()); return() }
    updateSelectInput(session, "load_run",
                      choices = stats::setNames(h$run_id, paste0(h$name, ifelse(nzchar(h$label), paste0(" – ", h$label), ""))))
  })

  # delete a stored PBPK profile (with confirmation)
  observeEvent(input$delete_run_btn, {
    req(input$load_run)
    nm <- pbpk_run_name(input$load_run)
    used <- 0L
    if (!is.null(vh <- vd_run_history())) used <- sum(vh$pbpk_profile == nm)
    showModal(modalDialog(title = "Delete PBPK profile?",
      tags$p(tags$strong(nm)),
      tags$p("This permanently removes the stored Simcyp results (including the .db file) from 'runs'. It cannot be undone."),
      if (used) tags$p(sprintf("%d stored PBPK-PD-VD outcome run(s) used this profile; their results stay, but their drug-exposure plot will no longer be available.", used)),
      footer = tagList(modalButton("Cancel"), actionButton("delete_run_ok", "Delete", class = "btn-danger"))))
  })
  observeEvent(input$delete_run_ok, {
    removeModal()
    id <- input$load_run
    if (!is.null(rv$run_dir) && basename(rv$run_dir) == id) { rv$res <- NULL; rv$run_dir <- NULL }
    ok <- delete_run(runs_root(), id)
    rv$history_tick <- rv$history_tick + 1
    showNotification(if (ok) "PBPK profile deleted." else "Could not delete that profile.", type = if (ok) "message" else "error")
  })

  observeEvent(input$load_run_btn, {
    req(input$load_run)
    load_result(file.path(runs_root(), input$load_run))
    # show the loaded run's settings in the scenario card
    s <- rv$res$spec
    updateSelectInput(session, "drug", selected = spec_drug(s))
    updateSelectInput(session, "pbpk_engine", selected = spec_engine(s))
    if (!is.null(s$workspace) && s$workspace %in% list_workspaces()) updateSelectInput(session, "workspace", selected = s$workspace)
    updateSelectInput(session, "population", selected = if (is.null(s$population_file)) "" else s$population_file)
    updateTextInput(session, "label", value = if (is.null(s$label)) "" else s$label)
    # The patient group the stored run belongs to, resolved from its own settings
    # whichever engine made it: a Simcyp run from its population file, another
    # engine's from the population it built. A run that matches no group restores
    # as "no group", which is what it is.
    g0 <- pbpk_group_of_spec(s)        # NA, not NULL, when the run matches no group
    updateSelectInput(session, "preset", selected = if (is.na(g0)) "" else g0)
    # [["..."]]: $pop would partial-match a Simcyp spec's population_file
    sp <- s[["pop"]]
    if (!is.null(sp)) {
      updateNumericInput(session, "n_trials", value = 1)
      updateNumericInput(session, "n_per_trial", value = as.integer(sp[["n"]]))
      for (id in c("seed", "age_min", "age_max", "prop_female"))
        if (!is.null(sp[[id]])) updateNumericInput(session, id, value = sp[[id]])
    }
    for (id in c("n_trials", "n_per_trial", "seed", "age_min", "age_max", "prop_female", "sub_dose", "sub_tau",
                 "sub_ndoses", "inh_dose", "inh_tau", "inh_ndoses", "duration"))
      if (!is.null(s[[id]])) updateNumericInput(session, id, value = s[[id]])
    showNotification(paste("Loaded", pbpk_run_name(input$load_run), "– its settings are shown in the scenario card."), type = "message")
    nav_select("page", "pbpk"); nav_select("pbpk_nav", "simulate")
  })

  output$current_run_info <- renderUI({
    validate(need(rv$res, "No run loaded."))
    m <- rv$res$meta
    head <- sprintf("%s · %s · %d subjects · %s engine time",
                    pbpk_run_name(basename(rv$run_dir)),
                    pbpk_engine_label(spec_engine(rv$res$spec)),
                    m$n_sub, format_secs(m$sim_secs))
    # meta$engine is the Simcyp engine VERSION and predates engine selection; which
    # simulator produced the run comes from its spec. Another engine records its own
    # versions under its own names, so the tail of this line is per engine.
    tail <- if (!is.null(m$simcyp_r)) sprintf(" · Simcyp R %s · engine V%s.", m$simcyp_r, m$engine)
      else if (!is.null(m$ospsuite)) sprintf(" · ospsuite %s · rSharp %s · population: %s.",
                                             m$ospsuite, m$rsharp, m$population %||% "not declared")
      else "."
    hint(paste0(head, tail))
  })

  # Settings as applied by the engine. A run that carries declared run-time patches
  # shows them as before → after, so a patch that changed nothing is visibly a
  # no-op and one that failed to match is visibly a failure.
  output$applied_table <- renderTable({
    req(rv$res)
    a <- rv$res$applied
    if (all(c("patch_from", "patch_to") %in% names(a))) {
      a$Change <- ifelse(is.na(a$patch_from), "",
                         ifelse(a$patch_from == a$patch_to,
                                paste0(a$patch_from, " (unchanged)"),
                                paste(a$patch_from, "→", a$patch_to)))
      a <- a[, c("setting", "set_ok", "engine_value", "Change")]
    }
    a
  }, hover = TRUE, spacing = "xs", width = "100%")

  output$dl_profiles <- downloadHandler(
    filename = function() paste0("profiles_", basename(rv$run_dir), ".csv"),
    content = function(file) {
      p <- rv$res$profiles
      p$compound <- res_labels()[p$series]
      utils::write.csv(p, file, row.names = FALSE)
    }
  )
  output$dl_spec <- downloadHandler(
    filename = function() paste0("settings_", basename(rv$run_dir), ".json"),
    content = function(file) file.copy(file.path(rv$run_dir, "spec.json"), file)
  )
  output$dl_demo <- downloadHandler(
    filename = function() paste0("demographics_", basename(rv$run_dir), ".csv"),
    content = function(file) utils::write.csv(rv$res$demo, file, row.names = FALSE)
  )

  session$onSessionEnded(function() {
    j <- isolate(rv$job)
    if (!is.null(j) && j$proc$is_alive()) j$proc$kill()
  })

  # PBPK-PD-VD outcome pages; PBPK runs feed their drug-exposure input
  vd_server(input, output, session, pbpk_tick = reactive(rv$history_tick))
  vd_explore_server(input, output, session, pbpk_tick = reactive(rv$history_tick))
  compare_server(input, output, session, pbpk_tick = reactive(rv$history_tick))
  drug_library_server(input, output, session, on_change = function() {
    lib_tick(lib_tick() + 1)
    updateSelectInput(session, "drug", choices = drug_choices(DRUGS), selected = isolate(input$drug))
  })
}

format_secs <- function(s) {
  if (!is.finite(s)) return("–")
  if (s < 60) sprintf("%.0f s", s) else if (s < 3600) sprintf("%d min %02d s", as.integer(s %/% 60), as.integer(round(s %% 60))) else
    sprintf("%d h %02d min", as.integer(s %/% 3600), as.integer(round((s %% 3600) / 60)))
}

shinyApp(ui, server)
