# ---------------------------------------------------------------------------
# PBPK-PD-VD outcome pages: UI builders and server logic.
# Uses the shared helpers defined in app.R (hint, num, field_group, mode_label,
# plot_downloads, format_secs) and the studio CSS.
# ---------------------------------------------------------------------------

# Patient groups in two tiers: clinical subgroups (fitted to the Singapore cohort) and
# model-derived exploratory phenotypes (Owens et al. clusters).
VD_TIERS <- c("Tier 1 · Clinical subgroups" = "t1", "Tier 2 · Exploratory phenotypes" = "t2")
mini_note <- function(text, kind = "info", icon_name = "circle-info")
  tags$div(class = paste("mini-note", kind), icon(icon_name), tags$span(text))
# The option that stands for "no PBPK profile at all". It is a sentinel in the profile
# selector rather than a separate control, because it answers the same question the
# selector does: where the drug exposure comes from.
VD_NO_PK <- "__no_pk__"
VD_NO_PK_LABEL <- "No exposure profile (effect-anchored PD only)"

# Drugs that can be simulated without a PBPK profile: those with at least one PD set
# that is effect-anchored, i.e. a fitted fractional effect with no concentration term.
vd_window_only_drugs <- function(drugs = DRUGS) {
  ids <- Filter(function(id) {
    any(vapply(drug_pd_sets(drugs[[id]]), function(s) identical(s$anchor, "effect"), TRUE))
  }, names(drugs))
  stats::setNames(unlist(ids), vapply(ids, function(i) drugs[[i]]$name, ""))
}

vd_tier_groups <- function(tier, model = VD_SPEC) {
  if (identical(tier, "t2")) stats::setNames(model$phenotypes$id, model$phenotypes$label)
  else stats::setNames(names(model$hosts), vapply(model$hosts, `[[`, "", "label"))
}
# compatibility messages, most serious first
vd_compat_notes <- function(items) {
  if (!length(items)) return(NULL)
  ord <- order(match(vapply(items, `[[`, "", "level"), c("error", "warn", "info")))
  tagList(lapply(items[ord], function(i)
    mini_note(i$text,
              switch(i$level, error = "warn", warn = "warn", "info"),
              if (identical(i$level, "info")) "circle-info" else "triangle-exclamation")))
}
fig <- function(...) tags$div(class = "figure-frame", ...)

# The note under the model selector: what the registry holds for these PD values and
# what the opt-in box would add. A pure function of the tiers, the state of the box
# and the PD set, so it can be checked without a Shiny session (see
# scripts/regression_validation_tiers.R section 10).
#
# The "cannot be used at all" reasons are rendered in EVERY case where the box is
# ticked and something is unavailable, including when nothing is validated. That last
# case used to return early, so with an all-unavailable registry the page said the
# reasons were listed below and then listed nothing.
vd_model_note_ui <- function(tiers, show_all, pd_set) {
  n_e <- length(tiers$exploratory); n_u <- length(tiers$unavailable)
  unavailable_notes <- function() {
    if (!n_u || !isTRUE(show_all)) return(NULL)
    lapply(names(tiers$unavailable), function(lab) {
      m <- tryCatch(vd_load_model(tiers$unavailable[[lab]]), error = function(e) NULL)
      why <- if (is.null(m)) "its registry entry could not be read." else vd_validation(m, pd_set)$why
      # the reason already names the model in most cases ("<label> has no
      # exposure-anchored form ..."), and reading the label twice in one sentence is
      # just noise, so the heading carries it and the reason starts after it
      if (startsWith(why, paste0(lab, " "))) why <- substring(why, nchar(lab) + 2L)
      mini_note(paste0(lab, " cannot be used with these PD values at all: ", why))
    })
  }
  if (!length(tiers$validated))
    return(tagList(
      mini_note(paste0(
        "No viral-dynamics model in the registry was fitted with these PD values. ",
        if (isTRUE(show_all))
          if (n_e) sprintf("The %d model%s listed above %s offered as an assumption, so any result is exploratory.",
                           n_e, if (n_e == 1) "" else "s", if (n_e == 1) "is" else "are")
          else "None can be used with them at all; the reasons are listed below."
        else
          sprintf("Tick the box above to simulate with one anyway%s; the result is exploratory.",
                  if (n_e) sprintf(" (%d could be used)", n_e) else "")),
        "warn", "triangle-exclamation"),
      unavailable_notes()))
  if (!(n_e + n_u)) return(NULL)
  if (!isTRUE(show_all))
    return(mini_note(sprintf("%d further model%s in the registry %s not fitted with these PD values and hidden.",
                             n_e + n_u, if (n_e + n_u == 1) "" else "s",
                             if (n_e + n_u == 1) "is" else "are")))
  if (!n_u) return(NULL)
  tagList(unavailable_notes())
}

vd_sim_page <- function() {
  scenario <- card(class = "patient-card input-col",
    card_header("Scenario", mode_label("PBPK-PD-VD")),
    card_body(
      field_group("Viral-dynamics model"),
      selectInput("vd_model", NULL, choices = vd_model_choices(), selected = VD_DEFAULT_MODEL),
      checkboxInput("vd_model_all", "Include models not fitted with these PD values", FALSE),
      uiOutput("vd_model_note"),
      field_group("Patients"),
      uiOutput("vd_tier_pick"),
      selectInput("vd_host", "Patient group", choices = vd_tier_groups("t1")),
      field_group("Drug exposure (PBPK)"),
      selectInput("vd_pbpk_run", "PBPK profile", choices = pbpk_run_choices()),
      # Shown only when "No exposure profile" is selected: with an effect-anchored PD
      # set there is no concentration to read, so the drug and the course length have
      # to be stated directly instead of coming from a PBPK run.
      uiOutput("vd_no_pk_inputs"),
      uiOutput("vd_pd_set"),
      uiOutput("vd_pk_chip"),
      uiOutput("vd_compat"),
      uiOutput("vd_host_note"),
      field_group("Timing"),
      sliderInput("vd_incub", "Infection to symptom onset (days · default 4)", min = 1, max = 6, value = 4, step = 0.5,
                  ticks = FALSE),
      checkboxInput("vd_incub_vary", "Vary between patients", TRUE),
      uiOutput("vd_incub_note"),
      sliderInput("vd_day", "Treatment start (days after symptom onset)", min = 0, max = 7, value = 3, step = 0.5),
      layout_columns(col_widths = c(6, 6),
        num("vd_n", "Virtual patients", 1000, 50, 10000, 50), num("vd_seed", "Seed", 2025, 1, NA, 1)),
      textInput("vd_label", "Run label (optional)", placeholder = "e.g. older adults, day 3"),
      uiOutput("vd_estimate"),
      tags$div(class = "run-row",
        actionButton("vd_run", "Simulate outcomes", icon = icon("play"), class = "btn-primary"),
        actionButton("vd_cancel", NULL, icon = icon("stop"), class = "btn-outline-secondary", title = "Cancel")),
      uiOutput("vd_job_status")))

  results <- tags$div(class = "main-col",
    uiOutput("vd_notice"),
    uiOutput("vd_empty"),
    conditionalPanel("output.vd_has_results",
      tags$div(class = "metric-strip", uiOutput("vd_metrics", inline = TRUE)),
      navset_card_tab(id = "vd_tabs", full_screen = TRUE,
        nav_panel("Viral load",
          checkboxInput("vd_show_traj", "Show individual patients (60)", FALSE),
          fig(tags$div(class = "figure-title", "Viral load over time"),
              plotOutput("vd_vl_plot", height = "420px"), plot_downloads("vd_vl_plot")),
          hint("Median, interquartile range (dark) and 5th–95th percentile (light) of log10 viral load; values below the LOD are shown at the LOD.")),
        nav_panel("Rebound",
          layout_columns(col_widths = c(6, 6),
            fig(tags$div(class = "figure-title", "Rebound magnitude"),
                plotOutput("vd_dv_plot", height = "330px"), plot_downloads("vd_dv_plot")),
            fig(tags$div(class = "figure-title", "Rebound probability by age band and sex"),
                plotOutput("vd_grp_plot", height = "330px"), plot_downloads("vd_grp_plot"))),
          hint("Rebound: viral load rises ≥1.0 log10 after the end of treatment above its on-treatment minimum. Bars: 95% Wilson interval.")),
        nav_panel("Drug exposure",
          fig(tags$div(class = "figure-title", "Antiviral plasma concentration"),
              plotOutput("vd_pk_plot", height = "380px"), plot_downloads("vd_pk_plot")),
          hint("Antiviral plasma concentrations from the selected PBPK profile (median, 5th–95th percentile). ",
               "The in vivo IC50 is the fitted potency reduction factor × in vitro IC50.")),
        nav_panel("By age and sex",
          tags$div(class = "table-frame", tableOutput("vd_group_table")),
          tags$div(class = "table-actions",
            downloadButton("vd_dl_subjects", "Patient-level results (CSV)", class = "btn-sm btn-outline-secondary"))))))

  tags$div(class = "page-top", tags$div(class = "sim-grid", scenario, results))
}

vd_runs_page <- function() {
  tags$div(class = "page-top",
    card(card_header("Stored outcome runs", mode_label("CACHED")),
      card_body(
        hint("Each run is stored in 'runs_vd', keyed by the PBPK profile, patient group, start day, number of patients, seed and model version."),
        tags$div(class = "table-frame", tableOutput("vd_runs_table")),
        layout_columns(col_widths = c(6, 6),
          selectInput("vd_load_run", "Select a run", choices = NULL, width = "100%"),
          tags$div(class = "run-actions",
            actionButton("vd_load_btn", "Load", icon = icon("folder-open"), class = "btn-sm btn-outline-primary"),
            actionButton("vd_delete_btn", "Delete", icon = icon("trash"), class = "btn-sm btn-outline-danger"))))),
    card(card_header("Current run"),
      card_body(uiOutput("vd_current_info"),
        tags$div(class = "figure-downloads", tags$span("Download:"),
          downloadLink("vd_dl_subjects2", "Patient-level results (CSV)", class = "btn btn-sm btn-outline-secondary"),
          downloadLink("vd_dl_bands", "Viral load bands (CSV)", class = "btn btn-sm btn-outline-secondary"),
          downloadLink("vd_dl_spec", "Settings (JSON)", class = "btn btn-sm btn-outline-secondary")))))
}

vd_model_page <- function() {
  mcard <- function(title, ...) card(class = "method-card", card_header(title), card_body(...))
  eq <- function(...) tags$div(class = "equation", ...)
  tags$div(class = "page-top", tags$div(class = "method-grid",
    mcard("Model structure",
      tags$p("Target-cell-limited viral dynamics with refractory cells and acquired immunity, driven by the nirmatrelvir ",
             "plasma concentration C(t) from the PBPK model (nM)."),
      eq("dS/dt = −βSV − φS·IP + ρR"), eq("dR/dt = φS·IP − ρR"), eq("dIE/dt = βSV − κ·IE"),
      eq("dIP/dt = κ·IE − (δ + m·s(t))·IP,  s(t) = 1/(1+exp(−(t−τ)/0.5))"),
      eq("dV/dt = π(1 − E(t))·IP − γV,  E(t) = Emax·C^h / (C^h + (prf·IC50)^h)"),
      hint("Time 0 is infection. Treatment starts at infection-to-symptom-onset (default log-normal, median 4 d, SDlog 0.35; ",
           "selectable 1–6 d) + the chosen day after symptom onset.")),
    mcard("This model", uiOutput("vd_model_about")),
    mcard("Patient groups", tableOutput("vd_host_table"),
      hint("Tier 1 groups use the PBPK population the paper used for them; the PK always comes from the PBPK profile you select. ",
           "Tier 2 phenotypes describe distinct viral kinetic patterns and are exploratory.")),
    mcard("Outcome definitions",
      tags$ul(
        tags$li(tags$strong("Rebound: "), "ΔV = maximum log10 VL after end of treatment − minimum during treatment; rebound if ΔV ≥ 1.0."),
        tags$li(tags$strong("Viral load at end of treatment: "), "log10 VL at the last day of the course (floored at the LOD)."),
        tags$li(tags$strong("Viral suppression: "), "(pre-treatment peak − on-treatment nadir) / pre-treatment peak × 100, on the log10 scale."),
        tags$li(tags$strong("Time to negativity: "), "days from treatment start until VL stays below the LOD (1.26 log10) for 2 days.")))))
}

# ---- server -----------------------------------------------------------------------------
vd_server <- function(input, output, session, pbpk_tick) {
  cfg <- APP_CONFIG
  rv <- reactiveValues(job = NULL, res = NULL, run_dir = NULL, tick = 0)
  busy <- reactive(!is.null(rv$job))
  observe(updateActionButton(session, "vd_cancel", disabled = !busy()))

  # which registry entry the scenario uses; the groups and read-out rules come from it
  sel_model <- reactive({
    id <- input$vd_model
    if (is.null(id) || !nzchar(id) || identical(id, VD_DEFAULT_MODEL)) VD_SPEC
    else tryCatch(vd_load_model(id), error = function(e) VD_SPEC)
  })
  # Which registry entries this drug's PD values were actually fitted with. The
  # selector offers those alone until the user asks for the rest, so "available"
  # and "validated for this molecule" are never the same list by accident.
  model_tiers <- reactive({
    d <- tryCatch(profile_drug(), error = function(e) NULL)
    if (is.null(d)) return(vd_models_by_tier(NULL))
    vd_models_by_tier(drug_pd_set(d, pd_set_id()))
  })

  # the model ids the selector is offering right now; one source for the choices
  # and for the guard, so the two cannot disagree
  offered <- reactive({
    tiers <- model_tiers()
    if (isTRUE(input$vd_model_all)) c(tiers$validated, tiers$exploratory) else tiers$validated
  })

  observe({
    off <- offered()
    ch <- if (!isTRUE(input$vd_model_all)) off else {
      tiers <- model_tiers(); g <- list()
      if (length(tiers$validated))   g[["Validated with these PD values"]] <- as.list(tiers$validated)
      if (length(tiers$exploratory)) g[["Exploratory · PD values fitted with another model"]] <- as.list(tiers$exploratory)
      g
    }
    sel <- isolate(input$vd_model)
    updateSelectInput(session, "vd_model",
                      choices  = if (length(off)) ch else character(),
                      selected = if (!is.null(sel) && sel %in% off) sel
                                 else if (length(off)) unname(off)[[1]] else NULL)
  })

  output$vd_model_note <- renderUI({
    d <- tryCatch(profile_drug(), error = function(e) NULL)
    vd_model_note_ui(model_tiers(), input$vd_model_all,
                     if (is.null(d)) NULL else drug_pd_set(d, pd_set_id()))
  })

  # the tier of the combination now selected, shown wherever the run is described
  validation <- reactive({
    d <- tryCatch(profile_drug(), error = function(e) NULL)
    vd_validation(sel_model(), if (is.null(d)) NULL else drug_pd_set(d, pd_set_id()))
  })
  # Tier 2 only exists for a model that defines phenotypes
  output$vd_tier_pick <- renderUI({
    m <- sel_model()
    if (!nrow(m$phenotypes)) return(NULL)
    radioButtons("vd_tier", NULL, choices = VD_TIERS, selected = isolate(input$vd_tier) %||% "t1")
  })

  # Tier 1 groups must use PK from their own population; Tier 2 phenotypes may use any profile.
  required_population <- reactive({
    h <- input$vd_host; m <- sel_model()
    if (is.null(h) || h %in% m$phenotypes$id || is.null(m$hosts[[h]])) NULL
    else m$hosts[[h]]$pbpk_population
  })

  # PBPK profiles available as drug-exposure input ("Latest (matching) run" first)
  observe({
    pbpk_tick(); rv$tick
    ch <- pbpk_run_choices(population = required_population())
    # The window-only option is offered whenever the drugs that could use it exist. It
    # is never the default: a profile, where there is one, stays the first choice.
    if (length(vd_window_only_drugs())) ch <- c(ch, stats::setNames(VD_NO_PK, VD_NO_PK_LABEL))
    sel <- isolate(input$vd_pbpk_run)
    updateSelectInput(session, "vd_pbpk_run", choices = if (length(ch)) ch else c("No matching PBPK profile" = ""),
                      selected = if (!is.null(sel) && sel %in% ch) sel else if (length(ch)) ch[[1]] else "")
  })

  # ---- running without a PBPK profile ---------------------------------------
  # An effect-anchored PD set is a fitted fractional reduction that applies while
  # treatment runs; it reads no concentrations, so the profile was only ever supplying
  # the drug's identity and the course length. Both are asked for directly here.
  #
  # Built for remdesivir, whose workspace is an IV infusion model the PBPK layer cannot
  # run; remdesivir was parked on 2026-12-05, so no drug on the platform currently has
  # an effect-anchored set and `vd_window_only_drugs()` is empty. The sentinel is then
  # never added to the profile selector and this whole control stays hidden. The path is
  # dormant, not removed: it comes back with the first effect-anchored drug.
  no_pk <- reactive(identical(input$vd_pbpk_run, VD_NO_PK))

  output$vd_no_pk_inputs <- renderUI({
    if (!no_pk()) return(NULL)
    ch <- vd_window_only_drugs()
    sel <- isolate(input$vd_no_pk_drug)
    tagList(
      selectInput("vd_no_pk_drug", "Drug", choices = ch,
                  selected = if (!is.null(sel) && sel %in% ch) sel else ch[[1]]),
      num("vd_no_pk_len", "Course length (days)", 10, 1, 60, 1))
  })

  no_pk_drug <- reactive({
    ch <- vd_window_only_drugs(); req(length(ch))
    id <- input$vd_no_pk_drug
    if (!is.null(id) && id %in% ch) id else unname(ch)[[1]]
  })
  pbpk_id <- reactive({
    req(input$vd_pbpk_run, !no_pk())
    id <- resolve_pbpk_run(input$vd_pbpk_run, population = required_population()); req(id)
    # guard against a stale selection from before the group changed
    pop <- required_population()
    if (!is.null(pop)) req(id %in% pbpk_history_for(pop)$run_id)
    id
  })
  pk_matches <- reactive({
    if (no_pk()) return(TRUE)                # nothing to match: there is no profile
    pop <- required_population()
    is.null(pop) || length(pbpk_run_choices(population = pop)) > 0
  })
  # drug of the selected PBPK profile: its PD values drive the outcome model. Without
  # a profile the drug is chosen directly, and everything downstream is unchanged.
  profile_drug <- reactive({
    pbpk_tick()
    drug_get(if (no_pk()) no_pk_drug() else spec_drug(pbpk_spec()))
  })
  # which of that drug's PD parameter sets to use; the selector appears only when there
  # is a choice. Without a profile only the effect-anchored sets can be offered, since
  # an exposure-anchored one would have no concentrations to read.
  pd_sets_offered <- reactive({
    d <- profile_drug(); ch <- drug_pd_set_choices(d)
    if (!no_pk()) return(ch)
    ch[vapply(ch, function(i) identical(drug_pd_set(d, i)$anchor, "effect"), TRUE)]
  })
  pd_set_id <- reactive({
    ch <- pd_sets_offered(); s <- input$vd_pd_set
    if (!is.null(s) && s %in% ch) s else {
      def <- drug_pd_default_id(profile_drug())
      if (def %in% ch) def else if (length(ch)) unname(ch)[[1]] else def
    }
  })
  output$vd_pd_set <- renderUI({
    ch <- pd_sets_offered()
    if (length(ch) < 2) return(NULL)
    sel <- isolate(input$vd_pd_set)          # isolate: this output also feeds pd_set_id()
    selectInput("vd_pd_set", "PD parameter set", choices = ch,
                selected = if (!is.null(sel) && sel %in% ch) sel else isolate(pd_set_id()))
  })
  pd_ready <- reactive(tryCatch(drug_pd_ready(profile_drug(), pd_set_id()), error = function(e) FALSE))
  # sel_model() falls back to the reference entry so the page can still lay itself
  # out. This asks the stricter question: is the selected id one the selector is
  # actually offering? Emptying a selectize does not always push a new value back
  # to the server, so the stale id must be checked against the offered list rather
  # than merely tested for being non-empty -- otherwise a page that says "no model
  # available" would still run the reference model.
  model_chosen <- reactive({
    id <- input$vd_model
    !is.null(id) && nzchar(id) && id %in% offered()
  })
  observe(updateActionButton(session, "vd_run",
                             disabled = busy() || !model_chosen() || !pk_matches() ||
                                        !pd_ready() || !vd_compat_ok(compat())))

  # jump to the PBPK Model with the paper preset for this group
  observeEvent(input$vd_go_pbpk, {
    key <- HOST_PRESET[[input$vd_host]]       # only the reference model's groups have presets
    nav_select("page", "pbpk"); nav_select("pbpk_nav", "simulate")
    if (!is.null(key)) updateSelectInput(session, "preset", selected = key)
  })

  # How late treatment may start comes from the selected entry's own cohort. The
  # reference model keeps 7 days, which is the value the slider has always had; the
  # DisCoVeRy entries allow 14, because their patients were hospitalised around day 9
  # and their published scenario was otherwise out of the slider's reach.
  observeEvent(sel_model()$id, {
    m <- sel_model()
    mx <- m$start_max_days
    if (is.null(mx) || !is.finite(mx)) mx <- 7
    cur <- isolate(input$vd_day)
    updateSliderInput(session, "vd_day", max = mx,
                      value = if (!is.null(cur) && cur <= mx) cur else min(cur %||% 3, mx))
    # The incubation prior belongs to the entry too, and unlike the slider's range it
    # CHANGES THE RESULT: the DisCoVeRy entries put symptom onset 5 days after
    # infection, not the reference model's 4. The engine falls back to the entry's own
    # median only when the spec carries none, and this page always sends one, so
    # without this every run of a literature entry would silently use the wrong prior.
    updateSliderInput(session, "vd_incub", value = m$incubation$median)
  })

  # two-tier patient groups
  observeEvent(list(input$vd_tier, sel_model()$id), {
    ch <- vd_tier_groups(if (is.null(input$vd_tier)) "t1" else input$vd_tier, sel_model())
    if (!length(ch)) return()
    sel <- isolate(input$vd_host)
    updateSelectInput(session, "vd_host", choices = ch,
                      selected = if (!is.null(sel) && sel %in% ch) sel else ch[[1]])
  }, ignoreInit = TRUE)

  pbpk_spec <- reactive({
    f <- file.path(runs_root(), pbpk_id(), "spec.json")
    req(file.exists(f))
    jsonlite::read_json(f)
  })
  # The profile's own facts, resolved whatever engine produced it: a Simcyp spec
  # states its regimen and population, another engine's does not and they are read
  # back out of the run instead (pbpk_profile_facts(), contract section 6). Reading
  # s$sub_ndoses directly here gave a PK-Sim profile an empty treatment length.
  pbpk_facts <- reactive({ f <- pbpk_profile_facts(pbpk_id()); req(!is.null(f)); f })
  pbpk_population <- reactive({
    p <- pbpk_facts()$population_short
    if (is.na(p) || identical(p, "not stated")) "workspace population" else p
  })
  trt_len <- reactive({
    if (no_pk()) return(as.numeric(input$vd_no_pk_len %||% 10))
    pbpk_facts()$days
  })

  output$vd_pk_chip <- renderUI({
    if (no_pk()) {
      dr <- profile_drug()
      ps <- drug_pd_set(dr, pd_set_id())
      ev <- unname(PD_EVIDENCE_LABELS[ps$evidence]); if (is.na(ev)) ev <- ps$evidence
      chip <- function(...) tags$span(class = "meta-chip", ...)
      return(tagList(tags$div(class = "meta-chips",
        chip(icon("pills"), dr$short),
        chip(icon("flask"), ev),
        chip(icon("calendar-days"), sprintf("%g days", trt_len())),
        chip(icon("user"), sprintf("%d subjects", as.integer(input$vd_n %||% 0)))),
        mini_note(paste0("No PBPK profile. This PD set is effect-anchored, so the exposure profile ",
                         "would contribute only the treatment window, which the course length above ",
                         "already gives. Drug concentrations are not simulated and the Drug exposure ",
                         "plot will be empty."))))
    }
    if (!pk_matches()) return(NULL)            # the note below explains what to do
    if (!length(pbpk_run_choices()))
      return(tags$div(class = "notice", "No PBPK profiles yet. Run one in PBPK Model → Simulation first."))
    s <- pbpk_spec(); fa <- pbpk_facts()
    freq <- if (!is.finite(fa$tau_h)) "" else
      switch(as.character(fa$tau_h), "12" = "BID", "24" = "QD", "8" = "TID", paste0("q", fa$tau_h, "h"))
    chip <- function(...) tags$span(class = "meta-chip", ...)
    dr <- profile_drug()
    ps <- drug_pd_set(dr, pd_set_id())
    ev <- unname(PD_EVIDENCE_LABELS[ps$evidence]); if (is.na(ev)) ev <- ps$evidence
    # a non-reference spec states no subject count either; the run's meta does
    n_sub <- if (!is.null(s$n_trials)) as.integer(s$n_trials) * as.integer(s$n_per_trial)
             else as.integer(s[["pop"]][["n"]] %||% NA)
    tagList(tags$div(class = "meta-chips",
      chip(icon("pills"), dr$short),
      chip(icon("flask"), ev),
      chip(icon("microchip"), pbpk_engine_label(fa$engine)),
      chip(icon("users"), sub("^Sim-", "", pbpk_population())),
      chip(icon("capsules"), if (is.finite(fa$dose_mg)) sprintf("%g mg %s", fa$dose_mg, freq) else "regimen not stated"),
      chip(icon("calendar-days"), if (is.finite(trt_len())) sprintf("%g days", trt_len()) else "length not stated"),
      if (!is.na(n_sub)) chip(icon("user"), sprintf("%d subjects", n_sub))),
      # everything else about this combination comes from vd_compat(), rendered below
      if (!drug_pd_ready(dr, ps$id))
        mini_note(sprintf("%s has no PD values yet (%s). Add them in the Drug Library to simulate outcomes.",
                          dr$antiviral$name, paste(drug_pd_missing(dr, ps$id), collapse = ", ")),
                  "warn", "triangle-exclamation"))
  })

  # one rule engine decides whether this model / PD set / patient group may run
  compat <- reactive({
    d <- profile_drug()
    vd_compat(sel_model(), drug_pd_set(d, pd_set_id()), input$vd_host, d)
  })
  output$vd_compat <- renderUI({
    # with nothing selected, sel_model()'s fallback would describe the reference
    # model as though it had been chosen
    if (!model_chosen())
      return(mini_note("No viral-dynamics model is selected, so outcomes cannot be simulated.",
                       "warn", "triangle-exclamation"))
    v <- validation()
    tagList(
      mini_note(paste0(v$label, ": ", v$why),
                if (identical(v$tier, "validated")) "ok" else "warn",
                if (identical(v$tier, "validated")) "circle-check" else "triangle-exclamation"),
      vd_compat_notes(compat()))
  })

  output$vd_host_note <- renderUI({
    h <- input$vd_host; req(h)
    if (h %in% VD_PHENOTYPES$id) return(mini_note("Exploratory phenotype: any PBPK profile can be used"))
    # required_population() already resolves the group against the SELECTED model, which
    # VD_HOSTS (the reference model's groups) cannot do for a literature entry.
    want <- required_population()
    if (no_pk()) return(mini_note("No PBPK profile is being used, so this group's PK population does not apply."))
    if (is.null(want)) return(mini_note("This group does not require PK from a particular population."))
    if (pk_matches()) return(mini_note(sprintf("Showing %s profiles only, as required for this group", sub("^Sim-", "", want)),
                                       "ok", "circle-check"))
    tags$div(
      mini_note(sprintf("No PBPK profile for %s yet. This group needs PK from that population.", sub("^Sim-", "", want)),
                "warn", "triangle-exclamation"),
      actionButton("vd_go_pbpk", sprintf("Set up a %s PBPK run", sub("^Sim-", "", want)), icon = icon("arrow-right"),
                   class = "btn-sm btn-outline-primary w-100"))
  })

  vd_spec_now <- reactive({
    # With no profile the spec names the drug instead of a PBPK run. `drug` is absent
    # from every run made before this existed and `pbpk_run_dir` from every window-only
    # run, so neither field disturbs the other kind's run id.
    src <- if (no_pk()) list(drug = no_pk_drug())
           else list(pbpk_run_dir = file.path(runs_root(), pbpk_id()))
    c(src,
      list(host = input$vd_host,
           day_after_onset = input$vd_day, trt_len_days = trt_len(), n = as.integer(input$vd_n),
           seed = as.integer(input$vd_seed), label = input$vd_label,
           incub_median = input$vd_incub, incub_vary = isTRUE(input$vd_incub_vary),
           # both are dropped from the run-id hash at their defaults, so old ids stay valid
           pd_set = pd_set_id(), model = sel_model()$id))
  })

  output$vd_incub_note <- renderUI({
    v <- input$vd_incub; req(v)
    m <- sel_model()                      # each entry has its own prior, not the reference's
    if (isTRUE(all.equal(v, m$incubation$median))) return(NULL)
    if (v < 3) return(mini_note("Below the paper's 3–6 d range: extrapolation", "warn", "triangle-exclamation"))
    mini_note(sprintf("Sensitivity analysis (%s was fitted at %g d)",
                      if (identical(m$id, VD_DEFAULT_MODEL)) "the model" else m$id, m$incubation$median))
  })

  output$vd_estimate <- renderUI({
    req(input$vd_pbpk_run, is.finite(input$vd_n), model_chosen())
    cached <- file.exists(file.path(vd_runs_root(), vd_run_id_for(vd_spec_now()), "results.rds"))
    tags$div(class = "run-estimate",
      sprintf("%s patients ≈ %s (plus ~5 s start-up).", format(as.integer(input$vd_n), big.mark = ","),
              format_secs(input$vd_n * 0.0055)),
      if (cached) tags$span(class = "cached", icon("check"), " Stored result available – loads instantly."))
  })

  load_vd <- function(run_dir) {
    rv$res <- readRDS(file.path(run_dir, "results.rds"))
    rv$run_dir <- run_dir
  }

  observeEvent(input$vd_run, {
    req(input$vd_pbpk_run)
    if (!model_chosen()) {
      showNotification(paste("No viral-dynamics model is selected. None in the registry was fitted with",
                             "these PD values; tick 'Include models not fitted with these PD values' to",
                             "run one as an exploratory combination."), type = "error", duration = 12)
      return()
    }
    if (!pk_matches()) { showNotification("This group needs a PBPK profile from its own population.", type = "error"); return() }
    if (!pd_ready()) { showNotification("This drug has no PD values yet (Drug Library).", type = "error"); return() }
    # the selector should never offer this pairing, but the worker refuses it too and
    # a clear message here beats a failed background job
    if (no_pk() && !vd_is_effect_anchored(drug_pd_set(profile_drug(), pd_set_id()))) {
      showNotification(paste("This PD set is exposure-anchored: it reads drug concentrations,",
                             "so it needs a PBPK profile."), type = "error", duration = 10)
      return()
    }
    bad <- vd_compat_errors(compat())
    if (length(bad)) { showNotification(bad[[1]]$text, type = "error", duration = 12); return() }
    s <- vd_spec_now()
    if (!is.finite(s$n) || s$n < 10 || s$n > 10000) {
      showNotification("Virtual patients must be between 10 and 10,000.", type = "error"); return()
    }
    d <- file.path(vd_runs_root(), vd_run_id_for(s))
    if (file.exists(file.path(d, "results.rds"))) {
      load_vd(d); showNotification("Loaded stored result for identical settings.", type = "message"); return()
    }
    rv$job <- start_vd_job(s, d)
  })

  observeEvent(input$vd_cancel, {
    req(rv$job); rv$job$proc$kill(); rv$job <- NULL
    showNotification("Outcome simulation cancelled.", type = "warning")
  })

  vd_msg <- reactiveVal(NULL)
  observe({
    req(rv$job); invalidateLater(800)
    j <- isolate(rv$job); st <- job_state(j)
    if (st$state == "running") { vd_msg(sub("^\\d{2}:\\d{2}:\\d{2} ", "", st$msg)); return() }
    rv$job <- NULL; vd_msg(NULL)
    if (st$state == "error") { showNotification(paste("Outcome simulation failed:", st$msg), type = "error", duration = NULL); return() }
    load_vd(j$run_dir); rv$tick <- rv$tick + 1
    showNotification(sprintf("Outcomes simulated for %d patients (%s).", rv$res$spec$n, format_secs(rv$res$meta$secs)), type = "message")
  })

  output$vd_job_status <- renderUI({
    j <- rv$job; if (is.null(j)) return(NULL)
    invalidateLater(800)
    el <- as.numeric(difftime(Sys.time(), j$started, units = "secs"))
    tags$div(class = "job-box", tags$div(class = "job-title", "Simulating outcomes", sprintf(" · %s elapsed", format_secs(el))),
             tags$div(class = "job-msg", vd_msg()))
  })

  output$vd_has_results <- reactive(!is.null(rv$res))
  outputOptions(output, "vd_has_results", suspendWhenHidden = FALSE)

  output$vd_empty <- renderUI({
    if (!is.null(rv$res)) return(NULL)
    card(class = "empty-state", card_body(tags$h3("No outcome simulation yet"),
      tags$p("Choose a PBPK profile, a patient group and the treatment start, then select Simulate outcomes.")))
  })

  output$vd_notice <- renderUI({
    req(rv$res)
    s <- rv$res$spec
    inc <- if (is.null(s$incub_median)) VD_SPEC$incubation$median else s$incub_median
    v <- tryCatch(vd_spec_validation(s), error = function(e) NULL)
    tags$div(class = "notice",
      tags$p(sprintf("Showing: %s · infection to onset %g d%s · treatment from day %g after symptom onset for %g days · %s patients · PBPK profile %s%s",
        vd_host_label(s$host), inc, if (isFALSE(s$incub_vary)) " (fixed)" else "", s$day_after_onset, s$trt_len_days,
        format(s$n, big.mark = ","),
        if (vd_spec_window_only(s))
          sprintf("none (%s, effect-anchored PD)", drug_get(spec_vd_drug(s))$short)
          else pbpk_run_name(basename(s$pbpk_run_dir)),
        if (nzchar(s$label %||% "")) paste0(" · ", s$label) else "")),
      # every result says whether its PD values were fitted with the model that produced it
      if (!is.null(v) && !identical(v$tier, "validated"))
        mini_note(paste0(v$label, " result: ", v$why), "warn", "triangle-exclamation"))
  })

  output$vd_metrics <- renderUI({
    req(rv$res)
    sub <- rv$res$subjects; sm <- vd_summary(sub)
    k <- sum(sub$rebound, na.rm = TRUE); ci <- 100 * wilson_ci(k, nrow(sub))
    q <- function(x, p) stats::quantile(x, p, na.rm = TRUE)
    # the LOD and the horizon belong to the entry THIS result was run with, not to the
    # reference model: they differ between entries (1.0 vs 1.26, 45 d vs 22 d)
    rspec <- tryCatch(vd_load_model(spec_vd_model(rv$res$spec)), error = function(e) VD_SPEC)
    horizon <- rspec$time_max - rspec$incubation$median
    tagList(
      tags$div(class = "metric-primary", tags$span(class = "metric-label", "Rebound probability"),
               tags$div(class = "metric-value", sprintf("%.1f%%", sm$rebound_pct)),
               tags$div(class = "metric-sub", sprintf("95%% CI %.1f–%.1f%% · median ΔV %.2f log10", ci[1], ci[2], sm$dV_median))),
      tags$div(tags$span(class = "metric-label", "Viral load at end of treatment"),
               tags$div(class = "metric-value", sprintf("%.2f log10", sm$vl_eot_median)),
               tags$div(class = "metric-sub", sprintf("IQR %.2f–%.2f · LOD %.2f", sm$vl_eot_lo, sm$vl_eot_hi, rspec$lod))),
      tags$div(tags$span(class = "metric-label", "Viral suppression"),
               tags$div(class = "metric-value", sprintf("%.0f%%", sm$suppression_median)),
               tags$div(class = "metric-sub", "median, from pre-treatment peak")),
      tags$div(tags$span(class = "metric-label", "Time to negativity"),
               tags$div(class = "metric-value", if (is.finite(sm$ttn_median)) sprintf("%.1f days", sm$ttn_median) else "–"),
               tags$div(class = "metric-sub", sprintf("from treatment start · %.0f%% reach it by day %.0f",
                                                      sm$ttn_reached_pct, horizon))))
  })

  vl_obj  <- reactive({ req(rv$res); plot_vd_bands(rv$res, isTRUE(input$vd_show_traj)) })
  dv_obj  <- reactive({ req(rv$res); plot_vd_dV(rv$res$subjects) })
  grp_obj <- reactive({ req(rv$res); validate(need(!is.null(plot_vd_rebound_groups(rv$res$subjects)), "No age/sex data in this PBPK run.")); plot_vd_rebound_groups(rv$res$subjects) })
  pk_obj  <- reactive({
    req(rv$res)
    validate(need(!vd_spec_window_only(rv$res$spec),
                  paste("This result was run without a PBPK profile. Its PD set is effect-anchored,",
                        "so no drug concentrations were simulated and there is nothing to plot.")))
    d <- rv$res$spec$pbpk_run_dir
    validate(need(file.exists(file.path(d, "results.rds")), "The PBPK run used for this result is no longer stored."))
    pr <- readRDS(file.path(d, "results.rds")); dr <- drug_get(spec_drug(pr$spec))
    set <- spec_pd_set(rv$res$spec, dr)        # the PD set this stored result was run with
    plot_vd_exposure(vd_pk_from_pbpk(pr, cfg$conc_unit, mw = drug_pd(dr, set)$MW), drug = dr, pd_set = set)
  })
  output$vd_vl_plot  <- renderPlot(vl_obj(), res = 96, bg = "transparent")
  output$vd_dv_plot  <- renderPlot(dv_obj(), res = 96, bg = "transparent")
  output$vd_grp_plot <- renderPlot(grp_obj(), res = 96, bg = "transparent")
  output$vd_pk_plot  <- renderPlot(pk_obj(), res = 96, bg = "transparent")

  fig_dl <- function(id, fn, ext, w = 10, h = 5.5) downloadHandler(
    filename = function() sprintf("%s_%s.%s", id, basename(rv$run_dir), ext),
    content = function(file) {
      g <- fn() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
      if (ext == "png") ggplot2::ggsave(file, g, width = w, height = h, dpi = 200, device = ragg::agg_png)
      else ggplot2::ggsave(file, g, width = w, height = h, device = grDevices::cairo_pdf)
    })
  for (p in list(list("vd_vl_plot", vl_obj, 10, 5.5), list("vd_dv_plot", dv_obj, 7, 5),
                 list("vd_grp_plot", grp_obj, 7, 5), list("vd_pk_plot", pk_obj, 10, 5.5))) local({
    pp <- p
    output[[paste0(pp[[1]], "_png")]] <- fig_dl(pp[[1]], pp[[2]], "png", pp[[3]], pp[[4]])
    output[[paste0(pp[[1]], "_pdf")]] <- fig_dl(pp[[1]], pp[[2]], "pdf", pp[[3]], pp[[4]])
  })

  output$vd_group_table <- renderTable({
    req(rv$res)
    sub <- rv$res$subjects
    validate(need(all(c("Age", "Sex") %in% names(sub)), "No age/sex data in this PBPK run."))
    sub$AgeBand <- vd_age_band(sub$Age)
    sub$Sex <- ifelse(sub$Sex == "F", "Female", ifelse(sub$Sex == "M", "Male", sub$Sex))
    rows <- lapply(split(sub, list(sub$AgeBand, sub$Sex), drop = TRUE), function(d) {
      s <- vd_summary(d)
      data.frame(`Age band` = as.character(d$AgeBand[1]), Sex = d$Sex[1], Patients = nrow(d),
                 `Rebound (%)` = sprintf("%.1f", s$rebound_pct), `Median ΔV` = sprintf("%.2f", s$dV_median),
                 `VL at end of treatment` = sprintf("%.2f", s$vl_eot_median),
                 `Suppression (%)` = sprintf("%.0f", s$suppression_median),
                 `Time to negativity (d)` = ifelse(is.finite(s$ttn_median), sprintf("%.1f", s$ttn_median), "–"),
                 check.names = FALSE)
    })
    all <- vd_summary(sub)
    rbind(do.call(rbind, rows), data.frame(`Age band` = "All", Sex = "", Patients = nrow(sub),
      `Rebound (%)` = sprintf("%.1f", all$rebound_pct), `Median ΔV` = sprintf("%.2f", all$dV_median),
      `VL at end of treatment` = sprintf("%.2f", all$vl_eot_median), `Suppression (%)` = sprintf("%.0f", all$suppression_median),
      `Time to negativity (d)` = ifelse(is.finite(all$ttn_median), sprintf("%.1f", all$ttn_median), "–"), check.names = FALSE))
  }, hover = TRUE, spacing = "s", width = "100%")

  subj_csv <- downloadHandler(
    filename = function() paste0("pdvd_patients_", basename(rv$run_dir), ".csv"),
    content = function(file) utils::write.csv(rv$res$subjects, file, row.names = FALSE))
  output$vd_dl_subjects <- subj_csv
  output$vd_dl_subjects2 <- subj_csv
  output$vd_dl_bands <- downloadHandler(
    filename = function() paste0("pdvd_vl_bands_", basename(rv$run_dir), ".csv"),
    content = function(file) utils::write.csv(rv$res$bands, file, row.names = FALSE))
  output$vd_dl_spec <- downloadHandler(
    filename = function() paste0("pdvd_settings_", basename(rv$run_dir), ".json"),
    content = function(file) file.copy(file.path(rv$run_dir, "spec.json"), file))

  # ---- runs page ----
  vd_hist <- reactive({ rv$tick; rv$res; ui_vd_runs(vd_run_history()) })
  output$vd_runs_table <- renderTable({ h <- vd_hist(); validate(need(!is.null(h), "No stored outcome runs yet.")); h[, setdiff(names(h), "run_id")] },
                                      hover = TRUE, spacing = "s", width = "100%")
  observe({
    h <- vd_hist()
    if (is.null(h)) { updateSelectInput(session, "vd_load_run", choices = character()); return() }
    updateSelectInput(session, "vd_load_run", choices = stats::setNames(h$run_id,
      paste0(h$finished, " – ", h$group, " – ", h$start, " – ", h$pbpk_profile, ifelse(nzchar(h$label), paste0(" – ", h$label), ""))))
  })
  observeEvent(input$vd_load_btn, {
    req(input$vd_load_run)
    load_vd(file.path(vd_runs_root(), input$vd_load_run))
    s <- rv$res$spec
    tier <- if (s$host %in% VD_PHENOTYPES$id) "t2" else "t1"
    updateRadioButtons(session, "vd_tier", selected = tier)
    updateSelectInput(session, "vd_host", choices = vd_tier_groups(tier), selected = s$host)
    updateSliderInput(session, "vd_day", value = s$day_after_onset)
    updateSliderInput(session, "vd_incub", value = if (is.null(s$incub_median)) VD_SPEC$incubation$median else s$incub_median)
    updateCheckboxInput(session, "vd_incub_vary", value = if (is.null(s$incub_vary)) TRUE else isTRUE(s$incub_vary))
    updateNumericInput(session, "vd_n", value = s$n); updateNumericInput(session, "vd_seed", value = s$seed)
    if (vd_spec_window_only(s)) {
      # restore the window-only selection, and with it the drug and course length the
      # stored run used, so the reloaded page describes the same scenario
      updateSelectInput(session, "vd_pbpk_run", selected = VD_NO_PK)
      updateSelectInput(session, "vd_no_pk_drug", selected = spec_vd_drug(s))
      updateNumericInput(session, "vd_no_pk_len", value = s$trt_len_days)
    } else if (basename(s$pbpk_run_dir) %in% pbpk_run_choices())
      updateSelectInput(session, "vd_pbpk_run", selected = basename(s$pbpk_run_dir))
    nav_select("page", "pdvd"); nav_select("pdvd_nav", "vd_sim")
  })
  # delete a stored outcome run (with confirmation)
  observeEvent(input$vd_delete_btn, {
    req(input$vd_load_run)
    showModal(modalDialog(title = "Delete outcome run?",
      "This permanently removes the stored results of this run from 'runs_vd'. It cannot be undone.",
      footer = tagList(modalButton("Cancel"), actionButton("vd_delete_ok", "Delete", class = "btn-danger"))))
  })
  observeEvent(input$vd_delete_ok, {
    removeModal()
    id <- input$vd_load_run
    if (!is.null(rv$run_dir) && basename(rv$run_dir) == id) { rv$res <- NULL; rv$run_dir <- NULL }
    ok <- delete_run(vd_runs_root(), id)
    rv$tick <- rv$tick + 1
    showNotification(if (ok) "Outcome run deleted." else "Could not delete that run.", type = if (ok) "message" else "error")
  })
  output$vd_current_info <- renderUI({
    validate(need(rv$res, "No run loaded."))
    h <- rv$res$hyper
    v <- tryCatch(vd_spec_validation(rv$res$spec), error = function(e) NULL)
    tagList(
      hint(sprintf("Run %s · %s · %d patients · %s · model %s%s", basename(rv$run_dir), vd_host_label(rv$res$spec$host),
                   rv$res$spec$n, format_secs(rv$res$meta$secs), rv$res$meta$spec_version,
                   if (!is.null(h$draw) && !is.na(h$draw)) sprintf(" · posterior draw %d (β_ΔV %.3f, β_TTN %.3f)", h$draw, h$beta_dV, h$beta_TTN) else "")),
      if (!is.null(v))
        mini_note(paste0(v$label, ": ", v$why),
                  if (identical(v$tier, "validated")) "ok" else "warn",
                  if (identical(v$tier, "validated")) "circle-check" else "triangle-exclamation"))
  })

  # ---- details page ----
  output$vd_host_table <- renderTable({
    m <- sel_model()
    t1 <- do.call(rbind, lapply(m$hosts, function(h)
      data.frame(Tier = if (identical(h$type, "typical")) "Typical patient" else "1 · Clinical",
                 Group = h$label,
                 `PBPK population (paper)` = if (is.null(h$pbpk_population)) "any" else h$pbpk_population,
                 check.names = FALSE)))
    t2 <- if (nrow(m$phenotypes))
      data.frame(Tier = "2 · Exploratory", Group = m$phenotypes$label,
                 `PBPK population (paper)` = "any", check.names = FALSE)
    rbind(t1, t2)
  }, hover = TRUE, spacing = "xs", width = "100%")

  # the Details page describes whichever model the scenario is set to
  output$vd_model_about <- renderUI({
    m <- sel_model()
    ev <- unname(PD_EVIDENCE_LABELS[m$evidence]); if (is.na(ev)) ev <- m$evidence
    chip <- function(...) tags$span(class = "meta-chip", ...)
    tagList(
      tags$div(class = "meta-chips",
               chip(icon("diagram-project"), m$label),
               chip(icon("flask"), ev),
               chip(icon("users"), if (is.null(m$cohort)) "cohort not recorded" else m$cohort),
               chip(icon("calendar-days"), sprintf("%g-day horizon", m$time_max)),
               chip(icon("ruler"), sprintf("LOD %.2f log10", m$lod))),
      if (!identical(m$id, VD_DEFAULT_MODEL))
        mini_note(paste("The equations and outcome definitions shown below are the fitted reference model's.",
                        "This model's own equations and parameters are in its registry entry and its source:",
                        m$source), "warn", "triangle-exclamation"),
      if (length(m$notes)) tags$ul(lapply(m$notes, function(n) tags$li(n))))
  })

  session$onSessionEnded(function() { j <- isolate(rv$job); if (!is.null(j) && j$proc$is_alive()) j$proc$kill() })
  invisible(rv)
}
