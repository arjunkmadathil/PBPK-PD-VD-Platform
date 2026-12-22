# ---------------------------------------------------------------------------
# Drug Library page: list the antivirals, edit their PD values, add new drugs.
# A drug lives in drugs/<id>/drug.json (+ its workspace). Saving rewrites that file and
# reloads the library, so the PBPK and PBPK-PD-VD pages pick up the change at once.
# ---------------------------------------------------------------------------

# Simcyp workspace summary straight from the file (no engine): version, compounds, population.
# Workspaces are large gzipped XML files, so results are cached per file path + modification time.
.wksz_cache <- new.env()
wksz_info <- function(path) {
  key <- paste(normalizePath(path, mustWork = FALSE), file.info(path)$mtime)
  if (!is.null(.wksz_cache[[key]])) return(.wksz_cache[[key]])
  out <- wksz_info_read(path)
  assign(key, out, envir = .wksz_cache)
  out
}
wksz_info_read <- function(path) {
  x <- tryCatch(readLines(gzfile(path), warn = FALSE), error = function(e) character())
  if (!length(x)) return(list(ok = FALSE, msg = "Not a readable Simcyp workspace (.wksz)."))
  hdr <- grep("<Workspace ", x, value = TRUE)[1]
  ver <- sub('.*version="([^"]+)".*', "\\1", hdr)
  nm <- unique(sub(".*<idName>(.*)</idName>.*", "\\1", grep("<idName>", x, value = TRUE)))
  pop <- unique(sub(".*<idLibraryName>(.*)</idLibraryName>.*", "\\1", grep("<idLibraryName>", x, value = TRUE)))
  list(ok = TRUE, version = ver, major = suppressWarnings(as.integer(sub("\\..*", "", ver))),
       substrate = nm[1], inhibitor1 = if (length(nm) > 1) nm[2] else NA, population = pop[1])
}

drug_status <- function(d) {
  ws <- drug_workspaces(d, app_dir())
  miss <- drug_pd_missing(d)
  ver <- vapply(ws, function(f) { i <- wksz_info(f); if (isTRUE(i$ok)) i$version else "?" }, "")
  eng <- as.integer(d$simcyp_version)
  ver_ok <- length(ws) && all(suppressWarnings(as.integer(sub("\\..*", "", ver))) == eng)
  list(workspaces = ws, versions = ver, version_ok = ver_ok, pd_missing = miss,
       ready_pbpk = length(ws) > 0 && ver_ok, ready_pdvd = length(miss) == 0)
}

drug_library_page <- function() {
  tags$div(class = "page-top",
    layout_columns(col_widths = c(7, 5),
      card(card_header("Edit or add a drug"),
        card_body(
          selectInput("dl_pick", "Drug", choices = NULL),
          uiOutput("dl_form"))),
      card(card_header("Workspace check"),
        card_body(
          hint("Reads the workspace file for its Simcyp version and compounds; the engine test loads it in the ",
               "drug's Simcyp version (no simulation, so it does not use a licence seat)."),
          uiOutput("dl_ws_info"),
          actionButton("dl_test", "Test workspace with the engine", icon = icon("vial-circle-check"),
                       class = "btn-sm btn-outline-primary w-100"),
          uiOutput("dl_test_result")))))
}

drug_library_server <- function(input, output, session, on_change) {
  rv <- reactiveValues(tick = 0, test_job = NULL, test_msg = NULL)
  reload <- function() { assign("DRUGS", load_drugs("drugs"), envir = globalenv()); rv$tick <- rv$tick + 1; on_change() }

  observe({
    rv$tick
    sel <- isolate(input$dl_pick)
    ch <- c(drug_choices(DRUGS), "+ Add a new drug" = "__new__")
    updateSelectInput(session, "dl_pick", choices = ch, selected = if (!is.null(sel) && sel %in% ch) sel else ch[[1]])
  })

  output$dl_table <- renderTable({   # (status table; not shown on the page at present)
    rv$tick
    do.call(rbind, lapply(DRUGS, function(d) {
      st <- drug_status(d); p <- drug_pd(d)
      data.frame(
        Drug = d$name,
        `Antiviral (MW)` = sprintf("%s (%s g/mol)", d$antiviral$name, ifelse(is.na(p$MW), "?", format(p$MW))),
        Booster = if (is.null(d$booster)) "–" else d$booster$name,
        `Simcyp` = paste0("V", d$simcyp_version),
        Workspace = if (!length(st$workspaces)) "missing" else paste0(basename(st$workspaces), " (V", st$versions, ")", collapse = "; "),
        `IC50 (nM) · Emax · Hill · prf` = if (st$ready_pdvd) sprintf("%g · %g · %g · %g", p$IC50, p$Emax, p$hill, p$prf) else "–",
        Status = if (st$ready_pbpk && st$ready_pdvd) (if (isTRUE(d$pd_placeholder)) "Ready · PD values are placeholders" else "Ready") else paste(c(
          if (isTRUE(d$pd_placeholder)) "PD values are placeholders (copied from nirmatrelvir)",
          if (!st$ready_pbpk) (if (!length(st$workspaces)) "add workspace" else "re-save workspace in the drug's Simcyp version"),
          if (!st$ready_pdvd) paste("PD values missing:", paste(st$pd_missing, collapse = ", "))), collapse = " · "),
        check.names = FALSE)
    }))
  }, hover = TRUE, spacing = "s", width = "100%")

  cur <- reactive({ rv$tick; id <- input$dl_pick; req(id); if (identical(id, "__new__")) NULL else DRUGS[[id]] })

  output$dl_form <- renderUI({
    d <- cur(); new <- is.null(d)
    v <- function(x, default = NULL) if (is.null(x)) default else x
    p <- if (new) list() else drug_pd(d)
    nz <- function(x) if (is.null(x) || (length(x) == 1 && is.na(x))) NA else x
    status <- if (!new) {
      st <- drug_status(d)
      if (!length(st$workspaces)) mini_note("No workspace yet.", "warn", "triangle-exclamation")
      else if (!st$version_ok) mini_note(sprintf("Workspace saved in Simcyp V%s: re-save it in V%s before running.", st$versions[1], d$simcyp_version),
                                         "warn", "triangle-exclamation")
      else if (!st$ready_pdvd) mini_note(paste("PD values missing:", paste(st$pd_missing, collapse = ", ")), "warn", "triangle-exclamation")
      else if (isTRUE(d$pd_placeholder)) mini_note("Ready · PD values are placeholders copied from nirmatrelvir.", "info")
      else mini_note("Ready for PBPK and PBPK-PD-VD simulations.", "ok", "circle-check")
    }
    tagList(
      status,
      if (new) textInput("dl_id", "Short id (folder name, letters/numbers)", placeholder = "e.g. molnupiravir"),
      layout_columns(col_widths = c(6, 6),
        textInput("dl_name", "Display name", v(d$name, "")), textInput("dl_short", "Short name", v(d$short, ""))),
      field_group("Pharmacokinetics (Simcyp)"),
      layout_columns(col_widths = c(6, 6),
        textInput("dl_antiviral", "Antiviral", v(d$antiviral$name, "")),
        num("dl_mw", "Molecular weight (g/mol)", nz(p$MW), 0, NA, 0.1)),
      layout_columns(col_widths = c(6, 6),
        textInput("dl_booster", "Booster (blank if none)", v(d$booster$name, "")),
        selectInput("dl_engine", "Simcyp version", c("V23" = 23, "V24" = 24, "V21" = 21), selected = v(d$simcyp_version, 23))),
      fileInput("dl_wksz", if (new) "Workspace (.wksz)" else "Replace workspace (.wksz, optional)", accept = ".wksz"),
      field_group("Pharmacodynamics (SARS-CoV-2)"),
      uiOutput("dl_pd_block"),            # one PD parameter set at a time
      layout_columns(col_widths = c(6, 6),
        textInput("dl_ref_label", "Efficacy reference label", v(d$efficacy_reference$label, "in vitro EC90")),
        num("dl_ref_nM", "Efficacy reference (nM)", nz(if (is.null(d$efficacy_reference$value_nM)) NA else as.numeric(d$efficacy_reference$value_nM)), 0, NA, 1)),
      textAreaInput("dl_refs", "References (one per line)", paste(unlist(v(d$references, list())), collapse = "\n"), rows = 3),
      if (!new && identical(d$id, DEFAULT_DRUG))
        mini_note("Reference drug: its PD values are the fitted model; change them only if you mean to.", "warn", "triangle-exclamation"),
      actionButton("dl_save", if (new) "Add drug to the library" else "Save changes", icon = icon("floppy-disk"),
                   class = "btn-primary w-100"))
  })

  # ---- PD parameter sets -------------------------------------------------------------
  # A drug can hold several PD sets; the form edits one at a time. Adding and deleting
  # write drug.json straight away; the values themselves are written by "Save changes".
  EVIDENCE_CHOICES <- stats::setNames(names(PD_EVIDENCE_LABELS), unname(PD_EVIDENCE_LABELS))

  # Reset to the default set only when the DRUG changes. cur() also recomputes after
  # every reload(), and resetting then would throw away the set just added or deleted.
  observeEvent(cur(), {
    d <- cur(); id <- if (is.null(d)) "" else d$id
    if (!identical(id, rv$set_drug)) {
      rv$set_drug <- id
      rv$set_id <- if (is.null(d)) NULL else drug_pd_default_id(d)
    }
  }, ignoreNULL = FALSE)
  observeEvent(input$dl_set, if (!is.null(input$dl_set)) rv$set_id <- input$dl_set)

  edit_set <- reactive({ d <- cur(); if (is.null(d)) NULL else drug_pd_set(d, rv$set_id) })

  # anchor is held separately so switching it re-renders only the value fields,
  # leaving the label/evidence/source edits above them intact
  observeEvent(list(cur(), rv$set_id), {
    s <- edit_set(); rv$anchor <- if (is.null(s)) "exposure" else s$anchor
  }, ignoreNULL = FALSE)
  observeEvent(input$dl_anchor, if (!is.null(input$dl_anchor)) rv$anchor <- input$dl_anchor)

  # the raw set list of a drug, synthesised from the legacy `pd` block when absent
  raw_sets <- function(d) {
    s <- d$pd_sets
    if (is.null(s) || !length(s)) list(c(d$pd, list(id = "default", label = "Default", default = TRUE))) else s
  }
  set_ids <- function(sets) vapply(sets, function(s) if (is.null(s$id)) "" else s$id, "")

  # write a drug back with a new set list, keeping the legacy `pd` block in step
  write_sets <- function(d, sets) {
    out <- d; out$folder <- NULL                       # added by load_drugs(), not part of the file
    di <- which(vapply(sets, function(x) isTRUE(x$default), logical(1)))
    di <- if (length(di)) di[1] else 1L
    f <- sets[[di]]
    out$pd_sets <- sets
    out$pd <- list(target = f$target, Emax = f$Emax, IC50_nM = f$IC50_nM,
                   hill = f$hill, prf = f$prf, prf_source = f$source)
    out <- out[!vapply(out, is.null, logical(1))]
    jsonlite::write_json(out, file.path("drugs", d$id, "drug.json"),
                         auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
    reload()
  }

  # stored outcome runs that named this set: deleting it would leave them unreadable
  runs_using_set <- function(drug_id, set_id) {
    dirs <- list.dirs(vd_runs_root(), recursive = FALSE)
    dirs <- dirs[file.exists(file.path(dirs, "spec.json"))]
    sum(vapply(dirs, function(x) {
      s <- tryCatch(jsonlite::read_json(file.path(x, "spec.json")), error = function(e) NULL)
      if (is.null(s) || !identical(s$pd_set, set_id)) return(FALSE)
      # the run's drug: from its PBPK profile, or named directly when it has none
      identical(tryCatch(spec_vd_drug(s), error = function(e) NA_character_), drug_id)
    }, logical(1)))
  }

  output$dl_pd_block <- renderUI({
    d <- cur(); new <- is.null(d)
    nz <- function(x) if (is.null(x) || (length(x) == 1 && is.na(x))) NA else x
    t0 <- function(x) if (is.null(x)) "" else x
    s <- if (new) list(label = "Default", evidence = "literature", target = "production",
                       cohort = NULL, source = NULL) else edit_set()
    req(!is.null(s))
    sets <- if (new) list(s) else drug_pd_sets(d)
    many <- length(sets) > 1
    tagList(
      if (many) selectInput("dl_set", "Editing PD set", choices = drug_pd_set_choices(d), selected = s$id),
      if (many) mini_note("Save before switching sets: switching re-reads the stored values."),
      layout_columns(col_widths = c(7, 5),
        textInput("dl_set_label", "Set label", t0(s$label)),
        selectInput("dl_evidence", "Evidence", EVIDENCE_CHOICES,
                    selected = if (is.null(s$evidence)) "literature" else s$evidence)),
      radioButtons("dl_anchor", "Effect is driven by",
                   c("Drug concentration (Emax, IC50, Hill, prf)" = "exposure",
                     "A fitted effect, with no concentration term" = "effect"),
                   selected = if (is.null(rv$anchor)) "exposure" else rv$anchor),
      selectInput("dl_target", "Drug acts on",
                  c("Viral production (π) — e.g. protease/polymerase inhibitors" = "production"),
                  selected = if (is.null(s$target)) "production" else s$target),
      mini_note("Infection (β) and viral clearance (γ) mechanisms are planned; all drugs act on viral production for now."),
      uiOutput("dl_pd_values"),
      textInput("dl_cohort", "Cohort the values come from", t0(s$cohort)),
      textInput("dl_prf_source", "Source / rationale", t0(s$source)),
      if (!new) tags$div(class = "run-actions",
        actionButton("dl_set_add", "Add a PD set", icon = icon("plus"), class = "btn-sm btn-outline-primary"),
        if (many) actionButton("dl_set_del", "Delete this set", icon = icon("trash"), class = "btn-sm btn-outline-danger")),
      if (!new && many)
        mini_note("The default set is the first one and cannot be switched here: run ids are keyed to it, and changing it would re-label stored runs. Edit drug.json deliberately if the default must change."))
  })

  output$dl_pd_values <- renderUI({
    s <- edit_set(); a <- if (is.null(rv$anchor)) "exposure" else rv$anchor
    nz <- function(x) if (is.null(x) || (length(x) == 1 && is.na(x))) NA else x
    g <- function(f) if (is.null(s)) NA else nz(s[[f]])
    if (identical(a, "effect"))
      tagList(
        layout_columns(col_widths = c(6, 6),
          num("dl_eps", "Fitted effect (fraction of viral production blocked, 0–1)", g("epsilon"), 0, 1, 0.01),
          num("dl_eps_sd", "Between-patient SD, logit scale (blank for none)", g("epsilon_iiv_sd"), 0, NA, 0.01)),
        mini_note("No concentration-effect term: the PBPK profile sets when treatment acts, not how strongly. Exploratory Analysis cannot vary this set.",
                  "warn", "triangle-exclamation"))
    else
      tagList(
        layout_columns(col_widths = c(6, 6),
          num("dl_ic50", "In vitro IC50 (nM)", g("IC50"), 0, NA, 0.1),
          num("dl_emax", "Emax (0–1)", g("Emax"), 0, 1, 0.001)),
        layout_columns(col_widths = c(6, 6),
          num("dl_hill", "Hill coefficient", g("hill"), 0, NA, 0.01),
          num("dl_prf", "Potency reduction factor (prf)", g("prf"), 0, NA, 0.1)))
  })

  observeEvent(input$dl_set_add, {
    d <- cur(); req(d)
    sets <- raw_sets(d)
    nid <- make.unique(c(set_ids(sets), "new_set"), sep = "_")[length(sets) + 1]
    sets[[length(sets) + 1]] <- list(id = nid, label = "New PD set", anchor = "exposure",
                                     target = "production", evidence = "literature")
    write_sets(d, sets)
    rv$set_id <- nid
    showNotification("PD set added. Fill in its values, then press Save changes.", type = "message")
  })

  observeEvent(input$dl_set_del, {
    d <- cur(); req(d)
    sets <- raw_sets(d); req(length(sets) > 1)
    i <- match(rv$set_id, set_ids(sets)); req(!is.na(i))
    if (isTRUE(sets[[i]]$default)) {
      showNotification("The default set cannot be deleted.", type = "error"); return() }
    used <- runs_using_set(d$id, sets[[i]]$id)
    if (used > 0) {
      showNotification(sprintf("%d stored outcome run%s used this set. Delete %s on the Runs page first.",
                               used, if (used == 1) "" else "s", if (used == 1) "it" else "them"), type = "error")
      return()
    }
    sets <- sets[-i]
    write_sets(d, sets)
    rv$set_id <- drug_pd_default_id(drug_get(d$id))
    showNotification("PD set deleted.", type = "message")
  })

  # workspace shown in the check panel: an uploaded file, else the drug's first workspace
  ws_path <- reactive({
    if (!is.null(input$dl_wksz)) return(input$dl_wksz$datapath)
    d <- cur(); if (is.null(d)) return(NULL)
    w <- drug_workspaces(d, app_dir()); if (length(w)) w[[1]] else NULL
  })
  output$dl_ws_info <- renderUI({
    f <- ws_path()
    if (is.null(f)) return(mini_note("No workspace yet: upload one in the form.", "warn", "triangle-exclamation"))
    i <- wksz_info(f)
    if (!isTRUE(i$ok)) return(mini_note(i$msg, "warn", "triangle-exclamation"))
    eng <- as.integer(if (is.null(input$dl_engine)) 23 else input$dl_engine)
    tagList(
      tags$div(class = "meta-chips",
        tags$span(class = "meta-chip", icon("file"), paste0("Simcyp V", i$version)),
        tags$span(class = "meta-chip", icon("capsules"), paste("Substrate:", i$substrate)),
        if (!is.na(i$inhibitor1)) tags$span(class = "meta-chip", icon("shield"), paste("Inhibitor 1:", i$inhibitor1)),
        tags$span(class = "meta-chip", icon("users"), i$population)),
      if (!identical(i$major, eng))
        mini_note(sprintf("Saved in Simcyp V%s, but this drug uses V%d. The R interface only loads workspaces saved in the same version: open it in the Simcyp V%d GUI and use File → Save As.",
                          i$version, eng, eng), "warn", "triangle-exclamation")
      else mini_note("Version matches the drug's Simcyp engine.", "ok", "circle-check"))
  })

  # engine load test (Initialise + SetWorkspace only)
  observeEvent(input$dl_test, {
    f <- ws_path(); req(f)
    d <- cur(); id <- if (is.null(d)) DEFAULT_DRUG else d$id
    cfg2 <- APP_CONFIG; cfg2$simcyp_version <- as.integer(input$dl_engine)
    dir <- file.path(runs_root(), "_wsinfo", paste0("test_", file_md5(f), "_v", input$dl_engine))
    unlink(dir, recursive = TRUE)
    tmpd <- list(simcyp_version = as.integer(input$dl_engine))
    job_cfg <- drug_engine_cfg(tmpd, APP_CONFIG)
    rv$test_msg <- NULL
    rv$test_job <- start_job("info", f, dir, cfg = job_cfg, drug = id, engine_from_drug = FALSE)
  })
  observe({
    req(rv$test_job); invalidateLater(800)
    st <- job_state(isolate(rv$test_job))
    if (st$state == "running") return()
    j <- isolate(rv$test_job); rv$test_job <- NULL
    rv$test_msg <- if (st$state == "done") list(ok = TRUE, text = "The engine loaded the workspace.") else {
      logs <- file.path(j$run_dir, c("engine_stdout.log", "engine_stderr.log"))
      txt <- unlist(lapply(logs[file.exists(logs)], readLines, warn = FALSE))
      why <- unique(trimws(grep("Cannot use|licen|failed", txt, value = TRUE, ignore.case = TRUE)))
      list(ok = FALSE, text = paste(c(st$msg, utils::tail(why, 2)), collapse = " · "))
    }
  })
  output$dl_test_result <- renderUI({
    if (!is.null(rv$test_job)) return(tags$div(class = "job-box", tags$div(class = "job-title", "Loading workspace in the engine…")))
    m <- rv$test_msg; if (is.null(m)) return(NULL)
    mini_note(m$text, if (m$ok) "ok" else "warn", if (m$ok) "circle-check" else "triangle-exclamation")
  })

  # save / add
  observeEvent(input$dl_save, {
    d <- cur(); new <- is.null(d)
    id <- if (new) tolower(gsub("[^A-Za-z0-9]", "", input$dl_id)) else d$id
    if (!nzchar(id)) { showNotification("Give the drug a short id.", type = "error"); return() }
    if (new && id %in% names(DRUGS)) { showNotification("That id is already in the library.", type = "error"); return() }
    if (!nzchar(input$dl_name) || !nzchar(input$dl_antiviral)) { showNotification("Enter a display name and the antiviral name.", type = "error"); return() }
    folder <- file.path("drugs", id); dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    ws <- if (new) list() else d$workspaces
    if (!is.null(input$dl_wksz)) {
      dest <- file.path(folder, input$dl_wksz$name)
      file.copy(input$dl_wksz$datapath, dest, overwrite = TRUE)
      ws <- list(gsub("\\\\", "/", dest))
    } else if (new) { showNotification("Upload the drug's Simcyp workspace.", type = "error"); return() }
    numv <- function(x) if (is.null(x) || is.na(x)) NULL else x
    chr0 <- function(x) if (is.null(x) || !nzchar(x)) NULL else x
    # The form edits ONE PD set (rv$set_id). Write it back and leave the others alone.
    sets <- if (new) list(list(id = "default", default = TRUE)) else raw_sets(d)
    i <- if (new) 1L else match(rv$set_id, set_ids(sets))
    if (is.na(i)) i <- 1L
    s <- sets[[i]]
    s$label    <- chr0(input$dl_set_label)
    s$anchor   <- input$dl_anchor
    s$target   <- input$dl_target
    s$evidence <- input$dl_evidence
    s$cohort   <- chr0(input$dl_cohort)
    s$source   <- chr0(input$dl_prf_source)
    s$prf_source <- NULL                     # superseded by `source` on a set
    if (identical(input$dl_anchor, "effect")) {
      s$epsilon <- numv(input$dl_eps); s$epsilon_iiv_sd <- numv(input$dl_eps_sd)
      s$epsilon_iiv_scale <- if (is.null(s$epsilon_iiv_sd)) NULL else "logit"
      s$Emax <- NULL; s$IC50_nM <- NULL; s$hill <- NULL; s$prf <- NULL
    } else {
      s$Emax <- numv(input$dl_emax); s$IC50_nM <- numv(input$dl_ic50)
      s$hill <- numv(input$dl_hill); s$prf <- numv(input$dl_prf)
      s$epsilon <- NULL; s$epsilon_iiv_sd <- NULL; s$epsilon_iiv_scale <- NULL
    }
    s <- s[!vapply(s, is.null, logical(1))]
    sets[[i]] <- s
    # the legacy `pd` block mirrors the default set, so the two can never drift apart
    di <- which(vapply(sets, function(x) isTRUE(x$default), logical(1)))
    di <- if (length(di)) di[1] else 1L
    f <- sets[[di]]
    pd_now <- list(target = f$target, Emax = f$Emax, IC50_nM = f$IC50_nM,
                   hill = f$hill, prf = f$prf, prf_source = f$source)
    out <- list(
      id = id, name = input$dl_name, short = if (nzchar(input$dl_short)) input$dl_short else input$dl_name,
      status_note = if (new) "Added from the Drug Library page." else d$status_note,
      antiviral = list(name = input$dl_antiviral, simcyp_compound = "Substrate", mw_g_per_mol = numv(input$dl_mw)),
      booster = if (nzchar(input$dl_booster)) list(name = input$dl_booster, simcyp_compound = "Inhibitor1") else NULL,
      simcyp_version = as.integer(input$dl_engine),
      workspaces = ws,
      standard_regimen = if (new) NULL else d$standard_regimen,
      pd_placeholder = if (new) NULL else d$pd_placeholder,
      pd = pd_now,
      pd_sets = sets,
      efficacy_reference = list(label = input$dl_ref_label, value_nM = numv(input$dl_ref_nM)),
      references = as.list(Filter(nzchar, trimws(strsplit(input$dl_refs, "\n")[[1]]))))
    out <- out[!vapply(out, is.null, logical(1))]
    jsonlite::write_json(out, file.path(folder, "drug.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
    reload()
    updateSelectInput(session, "dl_pick", selected = id)
    showNotification(sprintf("%s %s.", out$name, if (new) "added to the library" else "saved"), type = "message")
  })
}
