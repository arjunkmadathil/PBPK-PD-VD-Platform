# ---------------------------------------------------------------------------
# PBPK Model -> Run comparison (Phase G3)
# Two stored runs overlaid. Everything the figure cannot claim is stated on the
# figure. The logic is in R/compare.R; this file is only the page and its
# server, and it holds no knowledge of any particular engine.
# Uses the shared helpers from app.R (hint, mode_label, plot_downloads).
# ---------------------------------------------------------------------------

compare_page <- function() {
  tags$div(class = "page-top",
    card(card_header("Compare two stored runs", mode_label("TWO RUNS")),
      card_body(
        hint("Any two stored PBPK runs that share a molecule can be overlaid. Runs are matched on ",
             "the molecule, not on the series name: the same compound is the substrate in one run ",
             "and the booster in another, and matching on the series name would say two ritonavir ",
             "runs have nothing in common. Everything that differs between the two is read off ",
             "the runs and printed under the figure, because an overlay is only readable when ",
             "what differs between the two arms is stated."),
        layout_columns(col_widths = c(5, 5, 2),
          selectInput("cmp_a", "Run A", choices = NULL, width = "100%"),
          selectInput("cmp_b", "Run B", choices = NULL, width = "100%"),
          selectInput("cmp_compound", "Molecule", choices = NULL, width = "100%")),
        tags$div(class = "plot-controls",
          checkboxInput("cmp_log_y", "Log scale", FALSE)),
        uiOutput("cmp_problem"))),
    conditionalPanel("output.cmp_ok",
      card(card_header("Overlay", mode_label("MEDIAN TRACE")),
        card_body(
          tags$div(class = "figure-frame",
            tags$div(class = "figure-title", textOutput("cmp_title", inline = TRUE)),
            plotOutput("cmp_plot", height = "440px"),
            plot_downloads("cmp_plot")),
          hint("All four values are read over the last dosing interval — one interval from the ",
               "last dose — and computed from each arm's median trace by the same code, so the ",
               "two numbers are comparable. Tmax is measured from that dose, not from the start ",
               "of the study. They are deliberately not each run's own reported Cmax/AUC: ",
               "comparing those would fold a difference in definition into the difference ",
               "between the two arms."),
          tags$div(class = "table-frame", tableOutput("cmp_metrics")))),
      card(card_header("What differs between the two runs", mode_label("READ FROM THE RUNS")),
        card_body(
          tags$div(class = "table-frame", tableOutput("cmp_caveats")),
          hint("A row marked 'confounds the comparison' changes the predicted exposure, so the ",
               "overlay includes its effect as well; those are the rows repeated ",
               "in the figure caption. A plain 'differs' is a difference in how the two runs are ",
               "described rather than in what they predict — the same molecule being the ",
               "substrate in one run and the booster in the other, for instance. ",
               "'Run-time patches' are the declared model corrections ",
               "(docs/pbpk_engine_contract.md section 5); each one is listed with its before and ",
               "after value on the Runs page."),
          uiOutput("cmp_patch_note")))))
}

compare_server <- function(input, output, session, pbpk_tick) {
  cmp_choices <- reactive({
    pbpk_tick()
    # v3: only the runs the interface shows elsewhere (see ui_pbpk_runs in app.R)
    h <- ui_pbpk_runs(run_history())
    if (is.null(h)) character() else stats::setNames(h$run_id, h$name)
  })

  observe({
    ch <- cmp_choices()
    if (!length(ch)) {
      updateSelectInput(session, "cmp_a", choices = character())
      updateSelectInput(session, "cmp_b", choices = character())
      return()
    }
    keep <- function(cur, fallback) if (!is.null(cur) && cur %in% ch) cur else fallback
    updateSelectInput(session, "cmp_a", choices = ch,
                      selected = keep(isolate(input$cmp_a), ch[[1]]))
    updateSelectInput(session, "cmp_b", choices = ch,
                      selected = keep(isolate(input$cmp_b), ch[[min(2, length(ch))]]))
  })

  # The build either produces a comparison or a reason there isn't one. Both are
  # shown; a pair of runs that cannot be compared says why rather than drawing
  # an empty figure.
  cmp <- reactive({
    req(input$cmp_a, input$cmp_b)
    tryCatch(compare_build(input$cmp_a, input$cmp_b, input$cmp_compound),
             error = function(e) structure(list(msg = conditionMessage(e)), class = "cmp_error"))
  })
  cmp_ok <- reactive(!inherits(cmp(), "cmp_error"))

  output$cmp_ok <- reactive(cmp_ok())
  outputOptions(output, "cmp_ok", suspendWhenHidden = FALSE)

  observe({
    c0 <- cmp()
    if (!cmp_ok()) return()
    updateSelectInput(session, "cmp_compound", choices = c0$common, selected = c0$compound)
  })

  output$cmp_problem <- renderUI({
    c0 <- cmp()
    msgs <- character()
    if (inherits(c0, "cmp_error")) msgs <- c0$msg
    else if (length(c0$protocol_warnings))
      msgs <- c("The dosing protocol a run states disagrees with the profile it produced, so its ",
                "regimen cannot be taken at face value: ", paste(c0$protocol_warnings, collapse = " · "))
    if (!length(msgs)) return(NULL)
    tags$div(class = "notice", tags$p(paste(msgs, collapse = "")))
  })

  output$cmp_title <- renderText({
    c0 <- cmp(); req(cmp_ok())
    paste0(c0$compound, " — ", c0$arms[[1]]$name, "  vs  ", c0$arms[[2]]$name)
  })

  cmp_plot_obj <- reactive({
    c0 <- cmp(); req(cmp_ok())
    plot_compare(c0, log_y = isTRUE(input$cmp_log_y), unit = cfg$conc_unit)
  })
  # res and bg as the app's other figures: theme_studio() is built for a
  # transparent canvas over the card, not a white panel inside it.
  output$cmp_plot <- renderPlot(cmp_plot_obj(), res = 96, bg = "transparent")

  output$cmp_metrics <- renderTable({
    c0 <- cmp(); req(cmp_ok())
    m <- c0$metrics; req(!is.null(m))
    u <- cfg$conc_unit
    data.frame(
      Arm = m$arm,
      Subjects = ifelse(is.na(m$n), "", as.character(m$n)),
      Window = ifelse(is.na(m$t0), "", sprintf("%g–%g", signif(m$t0, 6), signif(m$t0 + m$tau, 6))),
      Cmax = signif(m$Cmax, 4), Tmax = signif(m$Tmax, 4),
      Cmin = signif(m$Cmin, 4), AUC = signif(m$AUCtau, 4),
      check.names = FALSE, stringsAsFactors = FALSE
    ) |> stats::setNames(c("Arm", "Subjects", "Last interval (h)", paste0("Cmax (", u, ")"),
                           "Tmax (h after dose)", paste0("Cmin (", u, ")"),
                           paste0("AUC over that interval (", u, "·h)")))
  }, striped = TRUE, spacing = "xs", width = "100%", na = "–")

  output$cmp_caveats <- renderTable({
    c0 <- cmp(); req(cmp_ok())
    cv <- c0$caveats
    data.frame(
      Aspect = cv$aspect,
      A = cv$a, B = cv$b,
      Verdict = ifelse(cv$same, "same",
                       ifelse(cv$confounds, "differs — confounds the comparison", "differs")),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }, striped = TRUE, spacing = "xs", width = "100%")

  output$cmp_patch_note <- renderUI({
    c0 <- cmp(); req(cmp_ok())
    live <- sum(vapply(c0$arms, function(a) a$n_patches_live, 0L))
    decl <- sum(vapply(c0$arms, function(a) a$n_patches, 0L))
    if (!decl) return(NULL)
    txt <- if (live) sprintf("%d of the %d declared run-time patches change a parameter value on these models.", live, decl)
           else sprintf("All %d declared run-time patches are no-ops on these models: each applied cleanly and left the value unchanged.", decl)
    hint(txt)
  })

  # Same shape as the other figure downloads in app.R: white background, PNG and PDF.
  cmp_fig_dl <- function(ext) downloadHandler(
    filename = function() sprintf("run_comparison_%s.%s",
                                  gsub("[^A-Za-z0-9]+", "_", isolate(cmp()$compound)), ext),
    content = function(file) {
      g <- cmp_plot_obj() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
      if (ext == "png") ggplot2::ggsave(file, g, width = 10, height = 6, dpi = 200, device = ragg::agg_png)
      else ggplot2::ggsave(file, g, width = 10, height = 6, device = grDevices::cairo_pdf)
    })
  output$cmp_plot_png <- cmp_fig_dl("png")
  output$cmp_plot_pdf <- cmp_fig_dl("pdf")
}
