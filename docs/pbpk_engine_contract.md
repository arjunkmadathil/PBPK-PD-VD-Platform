# The PBPK engine contract

The PBPK layer of this platform is an **adapter**. An engine supplies drug exposure; nothing
downstream knows or cares which simulator produced it. This file is the contract a new engine has
to satisfy, written down so that a second engine is an addition rather than a rewrite.

Status: **two engines run.** Simcyp is the reference engine and the only one that can drive the
PD-VD layer. PK-Sim runs through `R/pksim_worker.R` (`rSharp` 2.0.0.9003, `ospsuite` 13.0.1.9023)
and produces a ritonavir profile for the Paxlovid regimen, as a single individual or as a virtual
population it builds itself (§8); because there is no nirmatrelvir PK-Sim model, that run carries
the `inh` series only and cannot feed an outcome simulation. See Phase G in
`docs/scalability_plan.md`.

---

## 1. What an engine is, in code

`PBPK_ENGINES` in `R/engines.R` — one entry per engine, **data only**. An entry names the R file
and the function that runs it; the worker is ordinary R found by name. An engine entry never
carries executable code, exactly as a viral-dynamics registry entry never carries equations.

| Field | Meaning |
|---|---|
| `id` | the value that appears in a run spec's `engine` field |
| `label`, `short`, `vendor` | how it is named in the UI |
| `model_ext`, `model_label`, `model_dirs` | its model files: extension, what to call one, where to look |
| `worker_file`, `worker_fn` | the worker, called as `fn(job)` in a background process |
| `r_packages` | must all be installed for a run to be possible |
| `install_note`, `note` | shown to the user when unavailable, and on the Details page |

`pbpk_engine_available(id)` returns `list(ok, why)`. It is **not** applied as a gate to the
reference engine: the Simcyp path has always reported a missing package or licence from inside the
worker, with the licence hint, and that behaviour is deliberately unchanged.

---

## 2. What the worker is given

`start_job()` builds the job and launches it with `callr::r_bg`, so the engine never runs inside
the Shiny process:

```r
job = list(
  type    = "info" | "simulate",
  wksz    = absolute path to the engine's model file,   # historical name; any engine's model
  run_dir = absolute path to this run's output folder,
  cfg     = APP_CONFIG,
  engine  = the engine id,
  spec    = the run spec                                 # only for type == "simulate"
)
```

The worker must:

- write human-readable progress to `<run_dir>/status.log`, one line per step;
- end that file with a line containing ` DONE` on success, or ` ERROR <message>` on failure, and
  write the message to `<run_dir>/error.txt` — `job_state()` reads nothing else;
- write `<run_dir>/results.rds` for `type == "simulate"`, and `<run_dir>/wsinfo.rds` for
  `type == "info"`;
- never throw out of the worker: catch and report.

## 3. What the worker must produce

`results.rds` is one list. Every field below is read somewhere in the app, so all of them are
required unless marked optional.

| Field | Shape | Notes |
|---|---|---|
| `profiles` | data.frame `id`, `series`, `time`, `conc` | one row per subject per time point per series. `time` in hours from the first dose; `conc` in `APP_CONFIG$conc_unit` (mg/L) |
| `pk` | data.frame with at least `Dose`, `series`, and the per-dose values `analysis.R` summarises | `ProfileIndex` is stored as character, not integer64 |
| `demo` | data.frame `id` plus any of `Age`, `Sex`, `BW`, `HT`, `GFR`, `SerumCreatinine` | a column is shown only if it is present and complete |
| `spec` | the run spec it was given | echoed back verbatim |
| `applied` | data.frame `setting`, `set_ok`, `engine_value` | requested vs read back from the engine; shown on the Runs page |
| `meta` | list `sim_secs`, `n_sub`, `finished` | plus whatever else the engine wants to record |

`meta$engine` currently holds the Simcyp **engine version number**, not an engine id. It predates
engine selection and is left alone so stored results keep reading; which simulator produced a run
comes from `spec_engine(spec)`.

### The `series` names

Three fixed names, because the PD layer and every plot key off them:

| `series` | What it is |
|---|---|
| `sub_inh` | the antiviral as actually given (with its booster, if it has one) — **this is the series the PD-VD layer reads** |
| `sub_noinh` | the antiviral without the booster, for the DDI comparison (optional) |
| `inh` | the booster alone (optional) |

A drug with no booster produces `sub_inh` only, and its spec carries `no_booster = TRUE`.

These map naturally onto a PK-Sim model's **arms**: in the atorvastatin–ritonavir model already in
`pksimmodels/`, the control arm is `sub_noinh` and the inhibited arm is `sub_inh`.

## 4. Run identity

`run_id_for(spec)` hashes the model file's **contents** plus every setting. Three fields are
dropped from the key at their defaults so that older ids never move:

- `label` — always dropped; a label does not change a simulation.
- `drug` — dropped when it is the reference drug.
- `engine` — dropped when it is `simcyp`.

So naming `simcyp` explicitly hashes exactly as a run made before engines existed, while two
engines given the same settings are different results and get different ids.
`scripts/regression_engine_adapter.R` asserts both, and re-hashes every stored run.

A spec with no `engine` field means Simcyp. Nothing rewrites stored specs.

## 5. Declaring a model, and its run-time patches

Satisfying the contract makes an engine *runnable*; it does not make its numbers right. The
`.pkml` files in `pksimmodels/` are deliberately **not** patched — their READMEs say so — so a
model is useless to the adapter without the patch list that goes with it. Both live in the drug
entry, under `pbpk.<engine>.models`, and never in code:

```json
{ "file": "pksimmodels/.../Ritonavir ... 100mg BID 5d.pkml",
  "label": "...", "population": "...", "source": "...",
  "compounds": [ { "name": "Ritonavir", "series": "inh" } ],
  "patches": [ { "path": "**|Ritonavir|P-gp-fitted|kcat", "op": "scale_by_ref",
                 "factor": 1.41, "ref_path": "**|P-gp|Reference concentration",
                 "why": "...", "source": "pksimmodels/.../README.txt" } ] }
```

- `compounds` maps each compound to one of the three `series` names. A model that contributes no
  `sub_inh` cannot drive the PD-VD layer, and `spec_drives_pd()` keeps it out of that picker.
- `patches` take three ops: `set` (absolute), `scale` (× factor), `scale_by_ref`
  (× factor ÷ another parameter's value). Every patch needs a `why`; a patch with no stated
  reason is not reviewable.
- **A patch whose path matches nothing fails the run.** It is reported as `set_ok = FALSE` and the
  worker refuses rather than simulating a partly patched model.
- Every patch is reported in `applied` with its before and after value, so a patch that changes
  nothing on a given model is *visibly* a no-op rather than unmentioned. All five ritonavir
  patches are no-ops on the standalone model, because its P-gp reference concentration is already
  1.41 µmol/L — they are declared anyway, so that swapping in a merged model makes them live
  instead of forgotten.
- The worker loads with `loadFromCache = FALSE`. This is load-bearing: a `scale` patch multiplies
  what it finds, so a cached simulation holding last run's patched values would be scaled twice.
- The protocol (dose, interval, number of doses, duration) is **read back out of the model** and
  reported in `applied`, never taken from the declaration.

## 6. What a non-reference engine must report about its protocol

The reference engine is told its regimen, so the spec holds it. Another engine's model file holds
its own, and its spec deliberately does not repeat it (see §4 — storing settings the engine never
reads would mint new ids for identical results). So the only place the regimen can be known is the
worker's read-back. A non-reference worker must therefore write these three rows into `applied`:

| `setting` | `engine_value` |
|---|---|
| `dose_mg` | the dose per administration, in mg |
| `tau_h` | the dosing interval, in hours |
| `n_doses` | the number of doses |

`compare_regimen()` in `R/compare.R` reads the spec first and these rows second, and cross-checks
both against the `pk` table, which is engine-agnostic. A regimen a run *states* that disagrees with
the profile it *produced* is reported on the comparison page rather than silently used.

**One resolver for everything downstream.** `pbpk_profile_facts(run_id)` in `R/jobs.R` is the single
place that applies this order — spec first, `applied` rows second, `"not stated"` last — and it is
what the outcome page, the Exploratory page and the comparison view all read. It returns `dose_mg`,
`tau_h`, `n_doses`, `days`, `population`, `population_short` (the population clipped at its first
comma, which is all a chip can hold), `group`, `engine`, and `source`, the last naming which of the
two places the answer came from so the UI can say so. The answer is cached per run id and
invalidated by `results.rds`'s own mtime, because it is called from reactives that fire on every
tick and the results file is tens of megabytes.

This resolver is the reason the PD-VD chain is not Simcyp-only. Reading `s$sub_ndoses` directly —
which every outcome page did — gave a PK-Sim profile an empty treatment length, and an outcome run
with no treatment window is not a simulation. No page may read those spec fields again.

## 6a. Patient groups: what the population selector offers

A **group** is the scientific cohort (healthy adults, geriatric, general adults, moderate CKD). An
**engine's realisation** of a group is the population that engine actually runs for it. `PBPK_PRESETS`
in `R/jobs.R` holds the groups; each carries an `engines` block naming one realisation per engine:

```r
HV = list(label = "Healthy adults (Chinese HV, 20-64 y)", age = c(20, 64), sub_dose = 300,
          engines = list(
            simcyp = list(population = "Sim-Chinese Healthy Volunteers.lbrz", status = "validated"),
            pksim  = list(population = "Asian_Tanaka_1996", status = "stand_in", note = "...")))
```

Rules the registry and the page keep, pinned in §9 of `scripts/regression_pksim_adapter.R`:

- **The engine chooses the list.** `pbpk_group_choices(engine)` offers only groups that engine
  realises. A group an engine cannot run resolves to `NULL` and never appears as an inert entry.
  The reference engine's "Population file" select is hidden entirely for any other engine.
- **`status` is the team's acceptance, not a statement about the cohort.** `"validated"` means this
  realisation may be used for the group. `"stand_in"` means it may be used but is flagged in the
  list as `(stand-in)` and on the page as *"A STAND-IN, not the population the paper used"*.
  Changing a status is a scientific decision, not a code change: `Asian_Tanaka_1996` shipped as a
  stand-in and the team accepted it as validated for HV and Geri on **2026-12-06**.
- **A realisation that is not the paper's own population must say so, whatever its status.** This is
  the invariant that survives an upgrade. The page compares the realisation's population with the
  group's own and says one of three things — *"The population the paper used for this group."*,
  *"Accepted for this group, and not the population the paper used: …"*, or the stand-in warning —
  and the `note` is printed in the latter two. `Asian_Tanaka_1996` is validated for the Chinese HV
  group **and** a different source cohort, and its note still states the measured consequence: a
  ritonavir Cmax ratio of about 0.50 between the two. The regression script asserts that every
  realisation differing from the paper's population carries a non-empty note, so the word
  "validated" cannot be used to quietly drop the caveat.
- **The age range comes from the group, not from the Demographics controls.** A group that means
  "65-95 y" must build a 65-95 y population whatever else is on the page.
- **The outcome layer matches on the group, not the population name.** The viral-dynamics model JSON
  names a Simcyp population; `pbpk_history_for()` resolves that to a group and then accepts any
  engine's realisation of it. This is widening only — a run that matched by name before still does —
  and it is what lets a PK-Sim profile appear in the PD-VD picker beside the Simcyp ones.

## 6b. The same model file in two roles

`series` names a **role**, not a molecule: `sub_inh` is the drug as given, `sub_noinh` the drug
without its booster, `inh` the booster. The PD layer reads `sub_inh` and nothing else.

The ritonavir `.pkml` is therefore declared twice. Under `drugs/paxlovid` ritonavir is the booster
and maps to `inh`, so that run cannot drive PD — correctly. Under `drugs/ritonavir` ritonavir *is*
the antiviral and maps to `sub_inh`, so that run can. This is the whole unlock: data, not code. The
two declarations must patch the file identically, or they are not the same model; the regression
script compares the patch lists directly.

## 7. Comparing two engines

`R/compare.R` overlays two stored runs. Three rules make the overlay honest, and
`scripts/regression_engine_comparison.R` pins all three:

- **Runs are matched on the molecule, not on the series name.** The three series names are *roles*,
  not compounds. The stored Simcyp ritonavir-alone run is its own drug entry with no booster, so
  its ritonavir is `sub_inh`; the PK-Sim ritonavir model maps the same molecule to `inh`. Matching
  on the role name says those two runs share nothing, which is false. `compare_compound()` resolves
  the molecule — from the model declaration for a non-reference engine, from the drug entry for the
  reference one — and the difference in role becomes a stated caveat.
- **Both arms are measured over the same window**, one dosing interval from the last dose, from
  each arm's median trace, by the same code. Not from either engine's own `pk` table: a Simcyp
  run's final interval runs to the end of the study while PK-Sim's is a dosing interval, so
  comparing the two engines' own Cmin compared a trough with a washout concentration.
- **Everything that differs besides the engine is computed and printed on the figure** — model
  file, individuals, subject count, regimen, duration, output grid, patch count, role. Values are
  clipped in the caption to keep it readable; an aspect is never dropped. A figure that omits a
  confounder is the failure this view exists to prevent.

The output grid earns its own row because Cmax and Tmax are read off it: the PK-Sim model writes
every 0.1 h and the Simcyp runs every ~0.78 h, so part of any Cmax and Tmax difference is sampling,
not pharmacology.

## 8. Virtual populations an engine builds itself

The reference engine takes its population from a file the user picks (`.lbrz`). PK-Sim has no such
file: it **generates** a population from the PK-Sim database that ships inside `ospsuite`, so no
separate PK-Sim installation is needed. The two are different things and they are different
controls on the page.

An engine that can do this lists its populations in its registry entry, as data:

```r
populations = c("Asian_Tanaka_1996", "Japanese_Population", "European_ICRP_2002", ...)
```

The list is ospsuite's `HumanPopulation` minus `Pregnant` and `Preterm`, which are defined by
gestational age and reject the adult age range this page supplies. The worker checks the chosen
name against `ospsuite::HumanPopulation` itself, so a list that drifts from the package fails the
run instead of quietly building a different population.

When a population is asked for, the run spec gains a `pop` block and nothing else changes:

```json
"pop": { "population": "Asian_Tanaka_1996", "n": 10, "age_min": 20, "age_max": 64,
         "prop_female": 0.5, "seed": 1 }
```

- **Absent by default.** A run made without one hashes exactly as it did before populations
  existed, so the stored single-individual run still loads.
- **The seed is part of the run id**, because the population is drawn rather than read. A stored
  population run redraws the same individuals; `scripts/regression_pksim_adapter.R` §7 asserts it.
- **`run_id_for()` canonicalises the block** (numbers to double, fields sorted) before hashing.
  `jsonlite` writes a double `20` and reads it back as an *integer*, so without this a spec off the
  page and the same spec off disk hash differently and a stored run is never recognised as cached.
- **Read the block with `[["pop"]]`, never `$pop`.** `$` partial-matches on a list, and a Simcyp
  spec's `population_file` answers to `$pop`. Doing this wrong rewrites the hash key of every
  stored Simcyp run.
- **`proportionOfFemales` is a percentage in PK-Sim and a fraction everywhere here.** The ×100 is
  in `pksim_make_population()` and nowhere else.
- Everything about the population in `applied` is **read back off the population that was built** —
  the subject count, the seed PK-Sim reports, the age range and sex split actually drawn, each next
  to what was requested. With few subjects those differ, and the page says so rather than repeating
  the request back.
- **A population parameter that a declared patch also sets is refused.** The population is applied
  per individual *after* the patches, so it would overwrite one silently while the patch still read
  back as applied — the same failure §5 refuses for a patch that matches nothing.

### Demographics from a generated population

`populationToDataFrame()` returns PK-Sim **base** units, in which height is decimetres. Every value
goes through `ospsuite::toUnit()` against the simulation's own parameter; no conversion factor is
written down in this project.

| Column | Where it comes from |
|---|---|
| `Age`, `BW`, `HT` | the population, converted to years, kg and cm |
| `Sex` | PK-Sim's `MALE`/`FEMALE`, mapped to the `M`/`F` every stored Simcyp run uses |
| `GFR` | derived as PK-Sim's own identity, GFR = `GFR (specific)` × kidney volume, **after checking that identity holds on the loaded model**. If it does not, the column is left out rather than derived anyway |
| `SerumCreatinine` | absent — a PK-Sim population does not carry it |

The covariate plot offers only the columns the loaded run actually reports.

### What is still missing

**A nirmatrelvir PK-Sim model.** Until there is one, a PK-Sim run carries the booster only and
cannot drive the PD-VD layer, whatever its population.
