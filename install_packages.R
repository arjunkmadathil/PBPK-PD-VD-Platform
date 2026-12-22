# ---------------------------------------------------------------------------
# One-time setup on a new machine. Run from this folder:
#   setwd("<path to>/PBPK-PD-VD-Platform"); source("install_packages.R")
# ---------------------------------------------------------------------------
cran <- c("shiny", "bslib", "ggplot2", "callr", "digest", "jsonlite", "RSQLite", "rxode2", "ragg")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  message("Installing from CRAN: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
}

# rxode2 compiles the viral-dynamics model at run time, so Windows needs Rtools.
if (.Platform$OS.type == "windows" && !nzchar(Sys.which("make")) && !nzchar(Sys.getenv("RTOOLS45_HOME")) &&
    !nzchar(Sys.getenv("RTOOLS44_HOME"))) {
  message("\nNOTE: Rtools was not found. Install the Rtools version that matches your R ",
          "(https://cran.r-project.org/bin/windows/Rtools/) and restart RStudio before running the app.")
}

# Simcyp R package: not on CRAN. Install it from the Certara zip, for example:
#   install.packages("C:/path/to/Simcyp_23.0.64.zip", repos = NULL, type = "win.binary")
if (!requireNamespace("Simcyp", quietly = TRUE)) {
  message("\nNOTE: the Simcyp R package is not installed. The PBPK-PD-VD pages still work with the stored ",
          "PBPK profiles; new PBPK (Simcyp) runs need Simcyp Simulator V23 with a licence plus the Simcyp R package.")
}

ok <- vapply(cran, requireNamespace, logical(1), quietly = TRUE)
message("\nPackage check: ", paste(sprintf("%s %s", names(ok), ifelse(ok, "OK", "MISSING")), collapse = " · "))
