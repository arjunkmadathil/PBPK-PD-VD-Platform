# ---------------------------------------------------------------------------
# PBPK-PD-VD Model -> Exploratory Analysis
# Change the PD / viral-dynamics / immune parameters and their variability, then simulate
# one representative patient or a virtual cohort, optionally side by side with the fitted model.
# Uses the shared helpers from app.R / vd_ui.R (num, hint, field_group, mode_label, mini_note,
# plot_downloads, fig, format_secs) and the engine in vd_engine.R.
# ---------------------------------------------------------------------------

# Editable parameters: id, label, how it is shown ("ln" = natural log of the value), group
EX_PARAMS <- data.frame(
  key   = c("beta", "pi_rate", "phi", "rho", "delta", "ke", "cl_v", "V0",
            "m_acq", "tau_acq", "kappa", "Emax", "IC50", "hill", "prf"),
  label = c("ln β (infection rate)", "ln π (viral production)", "ln φ (refractory conversion)", "ln ρ (reversion)",
            "δ innate loss (/day)", "κ eclipse→productive (/day)", "γ virus clearance (/day)", "V₀ initial virus",
            "m acquired clearance (/day)", "τ immunity onset (day)", "switch width (day)",
            "Emax", "IC50 in vitro (nM)", "Hill coefficient", "prf potency reduction"),
  scale = c("ln", "ln", "ln", "ln", rep("nat", 11)),
  group = c(rep("vd", 8), rep("imm", 3), rep("pd", 4)),
  step  = c(0.1, 0.1, 0.1, 0.1, 0.05, 0.5, 1, 1, 0.5, 0.25, 0.1, 0.001, 1, 0.1, 1),
  stringsAsFactors = FALSE
)
EX_IIV <- data.frame(key = c("beta", "pi_rate", "phi", "delta", "m_acq", "tau_acq", "prf"),
                     label = c("β", "π", "φ", "δ", "m", "τ", "prf"), stringsAsFactors = FALSE)
EX_PAPER_IIV <- c(beta = 0.20, pi_rate = 0.20, phi = 0, delta = 0.20, m_acq = 0.25, tau_acq = 0.25, prf = 0.30)

ex_shown_default <- function(key, pd = NULL) {
  d <- vd_default_custom(pd); r <- EX_PARAMS[EX_PARAMS$key == key, ]
  v <- d[[key]]
  if (r$scale == "ln") round(log(v), 3) else signif(v, 4)
}

ex_param_inputs <- function(group) {
  rows <- EX_PARAMS[EX_PARAMS$group == group, ]
  cells <- lapply(seq_len(nrow(rows)), function(i)
    num(paste0("ex_", rows$key[i]), rows$label[i], ex_shown_default(rows$key[i]), step = rows$step[i]))
  do.call(layout_columns, c(list(col_widths = rep(6, length(cells))), cells))
}

vd_explore_page <- function() {
  d <- vd_default_custom()
  scenario <- card(class = "patient-card input-col",
    card_header("Exploratory scenario", mode_label("WHAT-IF")),
    card_body(
      field_group("Simulation"),
      radioButtons("ex_type", NULL, choices = c("Single patient (median exposure)" = "single", "Virtual cohort" = "cohort"),
                   selected = "cohort"),
      checkboxInput("ex_compare", "Compare with the fitted model", TRUE),

      field_group("Drug exposure (PBPK)"),
      selectInput("ex_pbpk_run", "PBPK profile", choices = pbpk_run_choices()),
      uiOutput("ex_pk_chip"),
      num("ex_exposure", "Exposure multiplier (× antiviral concentration)", 1, 0.05, 10, 0.1),
      uiOutput("ex_exposure_note"),

      field_group("Timing"),
      sliderInput("ex_incub", "Infection to symptom onset (days · default 4)", min = 1, max = 6, value = 4, step = 0.5, ticks = FALSE),
      conditionalPanel("input.ex_type == 'cohort'", checkboxInput("ex_incub_vary", "Vary between patients", TRUE)),
      sliderInput("ex_day", "Treatment start (days after symptom onset)", min = 0, max = 7, value = 3, step = 0.5),
      conditionalPanel("input.ex_type == 'cohort'",
        layout_columns(col_widths = c(6, 6), num("ex_n", "Virtual patients", 1000, 50, 10000, 50), num("ex_seed", "Seed", 2025, 1, NA, 1))),

      field_group("Viral dynamics"), ex_param_inputs("vd"),
      field_group("Immune response"), ex_param_inputs("imm"),
      field_group("Pharmacodynamics"), ex_param_inputs("pd"),
      conditionalPanel("input.ex_type == 'cohort'",
        field_group("Between-patient variability (SDlog)"),
        do.call(layout_columns, c(list(col_widths = rep(c(3, 3, 3, 3), length.out = nrow(EX_IIV))),
          lapply(seq_len(nrow(EX_IIV)), function(i)
            num(paste0("ex_sd_", EX_IIV$key[i]), EX_IIV$label[i], d$sd[[EX_IIV$key[i]]], 0, 2, 0.05)))),
        tags$div(class = "run-actions", style = "padding-top:0",
          actionButton("ex_iiv_paper", "Paper IIV (Tables S2–S3)", class = "btn-sm btn-outline-secondary"),
          actionButton("ex_iiv_fitted", "Fitted-model IIV", class = "btn-sm btn-outline-secondary"))),

      tags$div(class = "run-actions", style = "padding-top:6px",
        actionButton("ex_reset", "Reset all to fitted values", icon = icon("rotate-left"), class = "btn-sm btn-outline-secondary w-100")),
      uiOutput("ex_estimate"),
      tags$div(class = "run-row",
        actionButton("ex_run", "Run exploratory simulation", icon = icon("play"), class = "btn-primary"),
        actionButton("ex_cancel", NULL, icon = icon("stop"), class = "btn-outline-secondary", title = "Cancel")),
      uiOutput("ex_job_status")))

  results <- tags$div(class = "main-col",
    uiOutput("ex_notice"),
    uiOutput("ex_empty"),
    conditionalPanel("output.ex_has_results",
      tags$div(class = "metric-strip", uiOutput("ex_metrics", inline = TRUE)),
      navset_card_tab(id = "ex_tabs", full_screen = TRUE,
        nav_panel("Viral load",
          fig(tags$div(class = "figure-title", "Viral load over time"),
              plotOutput("ex_vl_plot", height = "420px"), plot_downloads("ex_vl_plot")),
          hint("Blue: your parameters · grey: fitted model (same PK, timing and seed). Cohort: median, IQR and 5th–95th percentile.")),
        nav_panel("Drug effect",
          fig(tags$div(class = "figure-title", "Inhibition of viral production by the antiviral"),
              plotOutput("ex_pd_plot", height = "380px"), plot_downloads("ex_pd_plot")),
          hint("E(t) = Emax·C^h / (C^h + (prf·IC50)^h) for the median-exposure PBPK subject (× exposure multiplier).")),
        nav_panel("Rebound",
          fig(tags$div(class = "figure-title", "Rebound magnitude"),
              plotOutput("ex_dv_plot", height = "340px"), plot_downloads("ex_dv_plot")),
          hint("Rebound: viral load rises ≥1.0 log10 after the end of treatment above its on-treatment minimum.")),
        nav_panel("Parameters",
          tags$div(class = "table-frame", tableOutput("ex_param_table")),
          tags$div(class = "table-actions",
            downloadButton("ex_dl_subjects", "Patient-level results (CSV)", class = "btn-sm btn-outline-secondary"))))))

  tags$div(class = "page-top", tags$div(class = "sim-grid", scenario, results))
}

# ---- plots -------------------------------------------------------------------------------
ex_vl_plot <- function(res, lod = VD_SPEC$lod) {
  arms <- list(`Your parameters` = res$custom, `Fitted model` = res$reference)
  arms <- arms[!vapply(arms, is.null, logical(1))]
  cols <- c(`Your parameters` = STUDIO$blue, `Fitted model` = STUDIO$grey)
  single <- identical(res$spec$explore_type, "single")
  s <- res$custom$subjects
  trt <- c(stats::median(s$t_trt), stats::median(s$t_stop))
  g <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = trt[1], xmax = trt[2], ymin = -Inf, ymax = Inf, fill = STUDIO$blue, alpha = 0.07) +
    ggplot2::geom_vline(xintercept = stats::median(s$incub), linetype = "dashed", colour = STUDIO$muted, linewidth = 0.4)
  for (nm in rev(names(arms))) {
    b <- arms[[nm]]$bands; b[, -1] <- lapply(b[, -1], function(x) pmax(x, lod)); b$arm <- nm
    if (!single) g <- g +
      ggplot2::geom_ribbon(data = b, ggplot2::aes(time, ymin = q05, ymax = q95, fill = arm), alpha = 0.10) +
      ggplot2::geom_ribbon(data = b, ggplot2::aes(time, ymin = q25, ymax = q75, fill = arm), alpha = 0.20)
    g <- g + ggplot2::geom_line(data = b, ggplot2::aes(time, q50, colour = arm), linewidth = if (nm == "Your parameters") 1.1 else 0.9)
  }
  g + ggplot2::geom_hline(yintercept = lod, linetype = "dotted", colour = STUDIO$warn, linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::scale_fill_manual(values = cols, name = NULL, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(0, 22, 2)) +
    ggplot2::labs(x = "Days since infection", y = "Viral load (log10 copies/mL)") + theme_studio()
}

ex_pd_plot <- function(res, pk, ref = vd_default_custom()) {
  cu <- res$spec$params
  p <- pk$profiles[[if (!is.null(res$pk_profile)) res$pk_profile else vd_median_profile(pk)]]
  C <- p$C_nM * res$spec$exposure_mult; C0 <- p$C_nM
  E <- function(C, q) 100 * q$Emax * C^q$hill / (C^q$hill + (q$prf * q$IC50)^q$hill)
  d <- rbind(data.frame(t = p$t_day, E = E(C, cu), arm = "Your parameters"),
             data.frame(t = p$t_day, E = E(C0, ref), arm = "Fitted model"))
  ggplot2::ggplot(d, ggplot2::aes(t, E, colour = arm)) + ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_colour_manual(values = c(`Your parameters` = STUDIO$blue, `Fitted model` = STUDIO$grey), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 100)) +
    ggplot2::labs(x = "Days since first dose", y = "Inhibition of viral production (%)") + theme_studio()
}

ex_dv_plot <- function(res, thr = VD_SPEC$rebound_threshold) {
  d <- rbind(data.frame(dV = res$custom$subjects$dV, arm = "Your parameters"),
             if (!is.null(res$reference)) data.frame(dV = res$reference$subjects$dV, arm = "Fitted model"))
  d <- d[is.finite(d$dV), ]
  ggplot2::ggplot(d, ggplot2::aes(dV, fill = arm)) +
    ggplot2::geom_histogram(binwidth = 0.2, boundary = 0, position = "identity", alpha = 0.55, colour = NA) +
    ggplot2::geom_vline(xintercept = thr, linetype = "dashed", colour = STUDIO$warn, linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = c(`Your parameters` = STUDIO$blue, `Fitted model` = STUDIO$grey), name = NULL) +
    ggplot2::labs(x = "Rebound magnitude ΔV (log10 copies/mL)", y = "Virtual patients") + theme_studio()
}

# ---- server --------------------------------------------------------------------------------
vd_explore_server <- function(input, output, session, pbpk_tick) {
  cfg <- APP_CONFIG
  rv <- reactiveValues(job = NULL, res = NULL, run_dir = NULL)
  busy <- reactive(!is.null(rv$job))
  observe({ updateActionButton(session, "ex_run", disabled = busy()); updateActionButton(session, "ex_cancel", disabled = !busy()) })
  root <- function() { d <- file.path(app_dir(), cfg$explore_runs_dir); dir.create(d, FALSE, TRUE); d }

  observe({
    pbpk_tick()
    ch <- pbpk_run_choices(); sel <- isolate(input$ex_pbpk_run)
    updateSelectInput(session, "ex_pbpk_run", choices = ch, selected = if (!is.null(sel) && sel %in% ch) sel else if (length(ch)) ch[[1]] else NULL)
  })
  pbpk_id <- reactive({ req(input$ex_pbpk_run); id <- resolve_pbpk_run(input$ex_pbpk_run); req(id); id })
  pbpk_spec <- reactive({ f <- file.path(runs_root(), pbpk_id(), "spec.json"); req(file.exists(f)); jsonlite::read_json(f) })
  # Engine-agnostic: a Simcyp spec states its regimen and population, another
  # engine's does not and they are read back out of the run instead. See
  # pbpk_profile_facts() and section 6 of docs/pbpk_engine_contract.md.
  pbpk_facts <- reactive({ f <- pbpk_profile_facts(pbpk_id()); req(!is.null(f)); f })
  trt_len <- reactive(pbpk_facts()$days)
  # drug of the selected profile: its Drug Library PD values are the starting point ("reference")
  ex_drug <- reactive(drug_get(spec_drug(pbpk_spec())))
  # Exploratory Analysis varies Emax/IC50/Hill/prf, so it works on the drug's DEFAULT
  # (exposure-anchored) PD set. An effect-anchored set has none of those values.
  ex_effect_anchored <- reactive(identical(drug_pd_set(ex_drug())$anchor, "effect"))
  ref_pd <- function(d) if (identical(d$id, DEFAULT_DRUG) || !drug_pd_ready(d)) NULL else drug_pd(d)
  observeEvent(ex_drug()$id, {
    d <- ex_drug(); pd <- ref_pd(d)
    for (k in c("Emax", "IC50", "hill", "prf")) updateNumericInput(session, paste0("ex_", k), value = ex_shown_default(k, pd))
    if (!identical(d$id, DEFAULT_DRUG) && !drug_pd_ready(d))
      showNotification(sprintf("%s has no PD values in the Drug Library yet; enter them on the left or in the Drug Library.", d$antiviral$name),
                       type = "warning")
  }, ignoreInit = TRUE)

  output$ex_pk_chip <- renderUI({
    s <- pbpk_spec(); fa <- pbpk_facts()
    pop <- if (identical(fa$population_short, "not stated")) "Workspace population"
           else sub("^Sim-", "", fa$population_short)
    freq <- if (!is.finite(fa$tau_h)) "" else
      switch(as.character(fa$tau_h), "12" = "BID", "24" = "QD", "8" = "TID", paste0("q", fa$tau_h, "h"))
    n_sub <- if (!is.null(s$n_trials)) as.integer(s$n_trials) * as.integer(s$n_per_trial)
             else as.integer(s[["pop"]][["n"]] %||% NA)
    chip <- function(...) tags$span(class = "meta-chip", ...)
    tagList(
      tags$div(class = "meta-chips", chip(icon("pills"), ex_drug()$short),
               chip(icon("microchip"), pbpk_engine_label(fa$engine)),
               chip(icon("users"), pop),
               chip(icon("capsules"), if (is.finite(fa$dose_mg)) sprintf("%g mg %s", fa$dose_mg, freq) else "regimen not stated"),
               chip(icon("calendar-days"), if (is.finite(trt_len())) sprintf("%g days", trt_len()) else "length not stated"),
               if (!is.na(n_sub)) chip(icon("user"), sprintf("%d subjects", n_sub))),
      if (ex_effect_anchored())
        mini_note(sprintf("%s uses an effect-anchored PD set, which has no IC50, Hill or prf to vary. Exploratory Analysis cannot be run for it yet; use the Simulation page.",
                          ex_drug()$antiviral$name), "warn", "triangle-exclamation"))
  })
  output$ex_exposure_note <- renderUI({
    if (!isTRUE(abs(input$ex_exposure - 1) > 1e-9)) return(NULL)
    mini_note("Scales concentrations directly; an approximation (ritonavir makes the PK nonlinear). For a real new regimen, run it in the PBPK Model.",
              "warn", "triangle-exclamation")
  })

  # parameter list (natural scale) from the inputs
  ex_params <- reactive({
    p <- vd_default_custom(ref_pd(ex_drug()))
    for (i in seq_len(nrow(EX_PARAMS))) {
      v <- input[[paste0("ex_", EX_PARAMS$key[i])]]; req(is.numeric(v), is.finite(v))
      p[[EX_PARAMS$key[i]]] <- if (EX_PARAMS$scale[i] == "ln") exp(v) else v
    }
    sd <- p$sd
    for (k in EX_IIV$key) { v <- input[[paste0("ex_sd_", k)]]; if (is.numeric(v) && is.finite(v)) sd[[k]] <- max(0, v) }
    p$sd <- sd
    p
  })
  set_inputs <- function(sd_only = NULL) {
    pd <- ref_pd(ex_drug()); d <- vd_default_custom(pd)
    if (is.null(sd_only)) for (k in EX_PARAMS$key) updateNumericInput(session, paste0("ex_", k), value = ex_shown_default(k, pd))
    sds <- if (is.null(sd_only)) d$sd else sd_only
    for (k in EX_IIV$key) updateNumericInput(session, paste0("ex_sd_", k), value = sds[[k]])
  }
  observeEvent(input$ex_reset, { set_inputs(); updateNumericInput(session, "ex_exposure", value = 1)
                                 showNotification("All parameters reset to the fitted model.", type = "message") })
  observeEvent(input$ex_iiv_paper, set_inputs(EX_PAPER_IIV))
  observeEvent(input$ex_iiv_fitted, set_inputs(vd_default_custom()$sd))

  ex_spec <- reactive({
    single <- identical(input$ex_type, "single")
    list(mode = "explore", explore_type = input$ex_type, pbpk_run_dir = file.path(runs_root(), pbpk_id()),
         day_after_onset = input$ex_day, trt_len_days = trt_len(),
         n = if (single) 1L else as.integer(input$ex_n), seed = if (single) 1L else as.integer(input$ex_seed),
         incub_median = input$ex_incub, incub_vary = !single && isTRUE(input$ex_incub_vary),
         exposure_mult = input$ex_exposure, compare = isTRUE(input$ex_compare), params = ex_params())
  })

  output$ex_estimate <- renderUI({
    s <- ex_spec()
    cached <- file.exists(file.path(root(), vd_run_id_for(s), "results.rds"))
    k <- s$n * (if (s$compare) 2 else 1)
    tags$div(class = "run-estimate", sprintf("%s simulated patient%s ≈ %s (plus ~5 s start-up).", format(k, big.mark = ","),
             if (k == 1) "" else "s", format_secs(k * 0.0055)),
             if (cached) tags$span(class = "cached", icon("check"), " Stored result available – loads instantly."))
  })

  observeEvent(input$ex_run, {
    s <- ex_spec()
    if (ex_effect_anchored()) {
      showNotification(sprintf("%s uses an effect-anchored PD set; Exploratory Analysis does not support it yet. Use the Simulation page.",
                               ex_drug()$antiviral$name), type = "error"); return() }
    if (s$explore_type == "cohort" && (!is.finite(s$n) || s$n < 10 || s$n > 10000)) {
      showNotification("Virtual patients must be between 10 and 10,000.", type = "error"); return() }
    if (!is.finite(s$exposure_mult) || s$exposure_mult <= 0) { showNotification("Exposure multiplier must be above 0.", type = "error"); return() }
    if (any(!is.finite(unlist(s$params[c("Emax", "IC50", "hill", "prf")])))) {
      showNotification("Enter the PD values (Emax, IC50, Hill, prf) for this drug.", type = "error"); return() }
    d <- file.path(root(), vd_run_id_for(s))
    if (file.exists(file.path(d, "results.rds"))) { rv$res <- readRDS(file.path(d, "results.rds")); rv$run_dir <- d
      showNotification("Loaded stored result for identical settings.", type = "message"); return() }
    rv$job <- start_vd_job(s, d)
  })
  observeEvent(input$ex_cancel, { req(rv$job); rv$job$proc$kill(); rv$job <- NULL; showNotification("Cancelled.", type = "warning") })

  msg <- reactiveVal(NULL)
  observe({
    req(rv$job); invalidateLater(800)
    j <- isolate(rv$job); st <- job_state(j)
    if (st$state == "running") { msg(sub("^\\d{2}:\\d{2}:\\d{2} ", "", st$msg)); return() }
    rv$job <- NULL; msg(NULL)
    if (st$state == "error") { showNotification(paste("Exploratory simulation failed:", st$msg), type = "error", duration = NULL); return() }
    rv$res <- readRDS(file.path(j$run_dir, "results.rds")); rv$run_dir <- j$run_dir
  })
  output$ex_job_status <- renderUI({
    j <- rv$job; if (is.null(j)) return(NULL); invalidateLater(800)
    tags$div(class = "job-box", tags$div(class = "job-title", "Simulating",
             sprintf(" · %s elapsed", format_secs(as.numeric(difftime(Sys.time(), j$started, units = "secs"))))),
             tags$div(class = "job-msg", msg()))
  })

  output$ex_has_results <- reactive(!is.null(rv$res)); outputOptions(output, "ex_has_results", suspendWhenHidden = FALSE)
  output$ex_empty <- renderUI({
    if (!is.null(rv$res)) return(NULL)
    card(class = "empty-state", card_body(tags$h3("No exploratory simulation yet"),
      tags$p("Change any parameters on the left (they start at the fitted values), then run. ",
             "With “Compare with the fitted model” on, both are simulated on the same PK, timing and seed.")))
  })

  # drug and reference values of the result on screen
  res_ref <- reactive({
    req(rv$res); f <- file.path(rv$res$spec$pbpk_run_dir, "spec.json")
    dr <- if (file.exists(f)) drug_get(spec_drug(jsonlite::read_json(f))) else drug_get(DEFAULT_DRUG)
    list(drug = dr, ref = vd_default_custom(ref_pd(dr)))
  })
  changed <- reactive({
    req(rv$res); cu <- rv$res$spec$params; d <- res_ref()$ref
    ch <- EX_PARAMS$label[vapply(EX_PARAMS$key, function(k) abs(cu[[k]] - d[[k]]) > 1e-9 * max(1, abs(d[[k]])), logical(1))]
    sdch <- EX_IIV$label[vapply(EX_IIV$key, function(k) abs((cu$sd[[k]] %||% 0) - (d$sd[[k]] %||% 0)) > 1e-9, logical(1))]
    c(ch, if (length(sdch)) paste0("SDlog of ", paste(sdch, collapse = ", ")),
      if (abs(rv$res$spec$exposure_mult - 1) > 1e-9) sprintf("exposure × %g", rv$res$spec$exposure_mult))
  })
  output$ex_notice <- renderUI({
    req(rv$res); s <- rv$res$spec; ch <- changed()
    tags$div(class = "notice", tags$p(sprintf("%s · PBPK profile %s · infection to onset %g d · treatment from day %g after onset for %g days",
      if (s$explore_type == "single") "Single patient (median exposure)" else sprintf("Virtual cohort of %s", format(s$n, big.mark = ",")),
      pbpk_run_name(basename(s$pbpk_run_dir)), s$incub_median, s$day_after_onset, s$trt_len_days)),
      tags$p(tags$strong("Changed from the fitted model: "), if (length(ch)) paste(ch, collapse = " · ") else "nothing (fitted values)"))
  })

  output$ex_metrics <- renderUI({
    req(rv$res)
    a <- vd_summary(rv$res$custom$subjects); b <- if (!is.null(rv$res$reference)) vd_summary(rv$res$reference$subjects)
    single <- identical(rv$res$spec$explore_type, "single")
    delta <- function(x, y, digits, unit = "") {
      if (is.null(y) || !is.finite(x) || !is.finite(y)) return("")
      f <- function(v, sign = FALSE) formatC(v, format = "f", digits = digits, flag = if (sign) "+" else "")
      paste0("fitted model ", f(y), unit, " (", f(x - y, TRUE), unit, ")")
    }
    sub1 <- rv$res$custom$subjects
    tagList(
      tags$div(class = "metric-primary", tags$span(class = "metric-label", if (single) "Rebound" else "Rebound probability"),
        tags$div(class = "metric-value", if (single) (if (isTRUE(sub1$rebound[1] == 1)) "Yes" else "No") else sprintf("%.1f%%", a$rebound_pct)),
        tags$div(class = "metric-sub", if (single) sprintf("ΔV %.2f log10%s", a$dV_median, if (!is.null(b)) sprintf(" · fitted model %.2f", b$dV_median) else "")
                 else delta(a$rebound_pct, b$rebound_pct, 1, "%"))),
      tags$div(tags$span(class = "metric-label", "Viral load at end of treatment"),
        tags$div(class = "metric-value", sprintf("%.2f log10", a$vl_eot_median)), tags$div(class = "metric-sub", delta(a$vl_eot_median, b$vl_eot_median, 2))),
      tags$div(tags$span(class = "metric-label", "Viral suppression"),
        tags$div(class = "metric-value", sprintf("%.0f%%", a$suppression_median)), tags$div(class = "metric-sub", delta(a$suppression_median, b$suppression_median, 0, "%"))),
      tags$div(tags$span(class = "metric-label", "Time to negativity"),
        tags$div(class = "metric-value", if (is.finite(a$ttn_median)) sprintf("%.1f days", a$ttn_median) else "not reached"),
        tags$div(class = "metric-sub", delta(a$ttn_median, b$ttn_median, 1, " d"))))
  })

  pk_now <- reactive({ req(rv$res); d <- rv$res$spec$pbpk_run_dir
    validate(need(file.exists(file.path(d, "results.rds")), "The PBPK profile used for this result is no longer stored."))
    vd_pk_from_pbpk(readRDS(file.path(d, "results.rds")), cfg$conc_unit, mw = drug_pd(res_ref()$drug)$MW) })
  vl_obj <- reactive({ req(rv$res); ex_vl_plot(rv$res) })
  pd_obj <- reactive({ req(rv$res); ex_pd_plot(rv$res, pk_now(), res_ref()$ref) })
  dv_obj <- reactive({ req(rv$res); validate(need(!identical(rv$res$spec$explore_type, "single"), "Rebound distribution is shown for virtual cohorts.")); ex_dv_plot(rv$res) })
  output$ex_vl_plot <- renderPlot(vl_obj(), res = 96, bg = "transparent")
  output$ex_pd_plot <- renderPlot(pd_obj(), res = 96, bg = "transparent")
  output$ex_dv_plot <- renderPlot(dv_obj(), res = 96, bg = "transparent")
  fig_dl <- function(id, fn, ext) downloadHandler(
    filename = function() sprintf("%s_%s.%s", id, basename(rv$run_dir), ext),
    content = function(file) {
      g <- fn() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
      if (ext == "png") ggplot2::ggsave(file, g, width = 10, height = 5.5, dpi = 200, device = ragg::agg_png)
      else ggplot2::ggsave(file, g, width = 10, height = 5.5, device = grDevices::cairo_pdf)
    })
  for (p in list(list("ex_vl_plot", vl_obj), list("ex_pd_plot", pd_obj), list("ex_dv_plot", dv_obj))) local({
    pp <- p
    output[[paste0(pp[[1]], "_png")]] <- fig_dl(pp[[1]], pp[[2]], "png")
    output[[paste0(pp[[1]], "_pdf")]] <- fig_dl(pp[[1]], pp[[2]], "pdf")
  })

  output$ex_param_table <- renderTable({
    req(rv$res); cu <- rv$res$spec$params; d <- res_ref()$ref
    show <- function(k, v) { r <- EX_PARAMS[EX_PARAMS$key == k, ]; if (r$scale == "ln") sprintf("%.3f", log(v)) else format(signif(v, 4)) }
    t1 <- data.frame(Parameter = EX_PARAMS$label,
                     `Fitted model` = vapply(EX_PARAMS$key, function(k) show(k, d[[k]]), ""),
                     `Your value` = vapply(EX_PARAMS$key, function(k) show(k, cu[[k]]), ""), check.names = FALSE)
    t2 <- data.frame(Parameter = paste("SDlog", EX_IIV$label),
                     `Fitted model` = sprintf("%.2f", vapply(EX_IIV$key, function(k) d$sd[[k]] %||% 0, 0)),
                     `Your value` = sprintf("%.2f", vapply(EX_IIV$key, function(k) cu$sd[[k]] %||% 0, 0)), check.names = FALSE)
    out <- rbind(t1, t2, data.frame(Parameter = "Exposure multiplier", `Fitted model` = "1",
                                    `Your value` = format(rv$res$spec$exposure_mult), check.names = FALSE))
    out$Changed <- ifelse(out$`Fitted model` != out$`Your value`, "●", "")
    out
  }, hover = TRUE, spacing = "xs", width = "100%")

  output$ex_dl_subjects <- downloadHandler(
    filename = function() paste0("exploratory_patients_", basename(rv$run_dir), ".csv"),
    content = function(file) {
      a <- rv$res$custom$subjects; a$arm <- "your parameters"
      b <- rv$res$reference$subjects; if (!is.null(b)) b$arm <- "fitted model"
      utils::write.csv(rbind(a, b), file, row.names = FALSE)
    })

  session$onSessionEnded(function() { j <- isolate(rv$job); if (!is.null(j) && j$proc$is_alive()) j$proc$kill() })
}
