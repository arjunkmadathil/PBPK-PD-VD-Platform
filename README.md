# Integrated PBPK–PD–VD Simulation Platform for Antiviral Therapy

A Shiny application that links physiologically based pharmacokinetics, a
pharmacodynamic inhibition layer, and a target-cell-limited viral dynamics
model into one chain, and reports the clinical outcomes that follow from it.

**The platform is a forward simulator.** The model parameters were estimated
once, from the datasets listed below. Nothing in this repository fits anything:
every scenario it produces is a forward simulation of an already-fitted system.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25543772.svg)](https://doi.org/10.5281/zenodo.25543772)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

This repository accompanies:

> Ng TM, Kolappurath Madathil A, Hoo GSR, Wang Z, Ng OT, Vasoo S, Young B,
> Chan ECY. *Model-Informed Antiviral Regimen Selection across Patient
> Populations: An Integrated PBPK–Pharmacodynamic–Viral Dynamics Platform*.
> Antiviral Research, 2026.

**Development repository:** <https://github.com/arjunkmadathil/PBPK-PD-VD-Platform>

**Archived version of record:** the release corresponding to the paper is
deposited at Zenodo, DOI
[10.5281/zenodo.25543772](https://doi.org/10.5281/zenodo.25543772). Cite that
DOI rather than the repository URL — it resolves permanently to the exact code
described in the paper, while this repository may continue to develop.

---

## What you can do without a Simcyp licence

Most of it. The stored PBPK concentration profiles ship with the repository, so
the viral-dynamics and outcome layers run on an ordinary R installation with no
commercial software:

- replay every stored outcome run behind the platform results in the paper
- change the treatment scenario — start day, course length, population size,
  seed — and re-simulate the viral-dynamics and outcome layers
- compare any two stored runs
- regenerate the paper's graphical abstract

**A Simcyp licence is required only to generate new PBPK exposure profiles**,
that is, to simulate a dose, formulation or population that is not already
stored here. See *Simcyp* below.

---

## Installation

Requires **R ≥ 4.3**.

```r
setwd("path/to/pbpk-pd-vd-platform")
source("install_packages.R")   # shiny, bslib, ggplot2, callr, digest,
                               # jsonlite, RSQLite, rxode2, ragg
```

`rxode2` compiles the viral-dynamics ODE system at run time, so it needs a
working C toolchain. On Windows install the [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
version matching your R and restart R before first use. macOS and Linux
normally already have one.

## Running

```r
shiny::runApp()
```

---

## Layout

| Path | What it holds |
|---|---|
| `app.R` | UI and server; the navigation decides which engines are surfaced |
| `R/vd_engine.R` | The viral-dynamics model and its solver |
| `R/vd_spec.R`, `R/vd_ui.R` | Scenario specification and its interface |
| `R/vd_explore.R` | The exploratory what-if layer |
| `R/jobs.R` | Background jobs, run caching, run history |
| `R/sim_worker.R` | Runs the Simcyp engine in a separate R process via `callr` |
| `R/analysis.R`, `R/compare.R` | Percentile profiles, per-dose PK, run comparison |
| `R/drug_library.R`, `drugs/` | Drug parameters and their provenance |
| `models/` | Viral-dynamics model definitions |
| `runs/` | Stored PBPK runs — specification and extracted profiles |
| `runs_vd/` | Stored outcome runs — specification and results |
| `scripts/regression_*.R` | Regression suites |
| `scripts/make_graphical_abstract.R` | Regenerates the paper's graphical abstract |
| `docs/` | Technical report, engine contract, figures |

### Stored runs

A run directory is self-describing: `spec.json` records every input, and
`results.rds` holds the output the application reads. Runs are addressed by a
short content hash of their specification, so a run id in the paper identifies
exactly one configuration.

The Simcyp engine's raw SQLite output (`simulation.db`, roughly 23 MB per run)
is **not** included — it is bulky, and it is Simcyp output rather than ours. The
extracted profiles in `results.rds` are what the application uses.

### Re-deriving a run id

Outcome run ids recompute exactly from the specification stored with the run:

```r
for (f in c("R/config.R", "R/drugs.R", "R/engines.R", "R/vd_spec.R",
            "R/vd_engine.R", "R/jobs.R")) source(f)
assign("DRUGS", load_drugs("drugs"), envir = globalenv())

id <- "c3c8bc700689"
identical(vd_run_id_for(readRDS(file.path("runs_vd", id, "results.rds"))$spec), id)
#> TRUE
```

All 43 stored outcome runs reproduce their id this way.

Two caveats, both deliberate rather than defects:

- Recompute from `results.rds`, not from `spec.json`. Reading the JSON back with
  `jsonlite::fromJSON(simplifyVector = TRUE)` collapses lists to vectors and
  turns doubles into integers, which changes the hash. Use
  `jsonlite::read_json()`, as the regression suites do, or the `results.rds`
  specification as above. The reasoning is recorded at `R/jobs.R:45-53`.
- **PBPK run ids cannot be recomputed from this repository.** A PBPK id hashes
  the MD5 of the Simcyp workspace that produced it (`R/jobs.R:37`), and the
  workspaces are licensed and not redistributed here. The ids remain valid
  provenance labels for the stored profiles; they are simply not verifiable
  without the workspace files.

---

## Reproducing the paper's graphical abstract

From the repository root:

```r
source("scripts/make_graphical_abstract.R")
```

It reads only stored run objects and the platform screenshots in
`docs/figures/platform_strips/`, and writes PNG and PDF to `docs/figures/`.
Nothing is re-simulated. If you run it from elsewhere, point the `PBPKVD_ROOT`
environment variable at the repository root.

---

## Simcyp

PBPK exposure is generated with the **Simcyp Simulator V23** (Certara) through
the Simcyp R package, following the workflow of Onasanwo et al., *CPT:PSP* 2025.

Simcyp is commercial, licensed software. Accordingly this repository contains
**no Simcyp workspaces (`.wksz`), no Simcyp system or population files, and no
engine binaries** — none of these are ours to redistribute. To generate new
PBPK profiles you need your own Simcyp Simulator V23 licence and the matching
Simcyp R package (version 23.x; the package and engine versions must agree).

Engine paths are configured in `R/config.R` and default to the standard Windows
install locations.

---

## Data

The model parameters were estimated once, from:

- untreated cohorts — mainland China (n = 1,721) and Hong Kong (n = 104)
- a treated cohort — Singapore Omicron (n = 791; 48 with four or more readings)
- in vitro potency — published E<sub>max</sub>, IC<sub>50</sub> and Hill assays
- clinical PK — published nirmatrelvir–ritonavir pharmacokinetics in Chinese adults

**No individual-level patient data are included in this repository.** What ships
here are the fitted parameters and the posterior effect draws derived from those
analyses. Access to the underlying clinical data is governed by the original
studies and their ethics approvals; see the paper's data availability statement.

---

## Scope

The stored outcome runs start treatment on a fixed day rather than sampling it
from the observed infection-to-treatment distribution. They therefore reproduce
the direction of each effect reported in the paper, not the absolute rebound
percentages of the cohort analyses, which were run separately at a larger
population size. Compare trends, not magnitudes.

---

## Licence

MIT — see [`LICENSE`](LICENSE).

The copyright holder line in that file still needs to be set; everything else
is complete.

## How to cite

Please cite **both** the paper and the archived software.

**Paper**

> Ng TM, Kolappurath Madathil A, Hoo GSR, Wang Z, Ng OT, Vasoo S, Young B,
> Chan ECY. Model-Informed Antiviral Regimen Selection across Patient
> Populations: An Integrated PBPK–Pharmacodynamic–Viral Dynamics Platform.
> *Antiviral Research*, 2026.

**Software**

> Ng TM, Kolappurath Madathil A, Hoo GSR, Wang Z, Ng OT, Vasoo S, Young B,
> Chan ECY. *Integrated PBPK–PD–VD Simulation Platform for Antiviral Therapy*,
> version 3.0.0. Zenodo, 2026.
> doi:[10.5281/zenodo.25543772](https://doi.org/10.5281/zenodo.25543772)

`CITATION.cff` carries the same information in machine-readable form; GitHub
renders it as a "Cite this repository" button, and Zenodo imports the author
list from it.

## Contact

Issues and questions about the software: please open a GitHub issue.

Correspondence about the study: Eric Chun Yong Chan, Department of Pharmacy and
Pharmaceutical Sciences, National University of Singapore —
<phaccye@nus.edu.sg>.
