# MSNoise Architecture Reference

*Reference for contributors and AI coding assistants. Read it before touching workflow, jobs or lineage. User documentation: `msnoise/guide/` and the step modules (§18); "Using MSNoise with an AI assistant" in the docs explains how users should give an assistant this repository.*

---

## 0. Session protocol (contributors and AI assistants)

**Always do this at the start of a session:**

1. `git fetch origin` and start a branch from `origin/master` (`git switch -c <topic> origin/master`)
2. Read this file
3. Run the fast tests (§15) to confirm the baseline
4. Never modify the DB schema or `declare_tables()` without understanding §10

**Change workflow** (2026-12):
- Claude works on a topic branch, pushes it and opens a PR against `master`; CI must be green.
- Thomas merges. Never push to `master` directly.
- Commits are authored as Thomas (`git -c user.name="Thomas Lecocq" -c user.email="thlecocq@gmail.com" commit …`).
- Commits, pushes and PRs are signed solely by Thomas's user (`git -c user.name="Thomas Lecocq" -c user.email="thlecocq@gmail.com"`): never Claude Code in any form — no `Co-Authored-By` / `Claude-Session` trailers, no "Generated with/by Claude Code" footer or session link in PRs (public repository). The session's GitHub API proxy appends such a footer to every PR body it creates **or edits** (it cannot be removed from the session): push branches only and let Thomas open the PRs.
- PR labels: `documentation` (+ `build_doc` to publish the preview) for docs changes.
- MSNoise 2.0 is new and breaking: no deprecation paths, no `msnoise db upgrade` migration notes, no 1.x-compatibility scaffolding for renamed or removed parameters.
- Documentation lives in the Python files (§18); `.rst` pages are stubs.

---

## 1. The Workflow Graph

MSNoise uses a directed acyclic graph (DAG) of **WorkflowSteps** connected by **WorkflowLinks**.

```
global_1 ──► preprocess_1 ──► cc_1 ──► filter_1 ──► stack_1 ─ ─ ─ paired ─ ─ ┐
                                              │                                ▼
                                              └──────────────────────────► refstack_1 ──► mwcs_1 ──► mwcs_dtt_1 ──► mwcs_dtt_dvv_1
                                                                                     ├──► stretching_1 ──► stretching_dvv_1
                                                                                     ├──► wavelet_1 ──► wavelet_dtt_1 ──► wavelet_dtt_dvv_1
                                                                                     └──► spectro_1 ──► spectro_dvv_1      (opt-in)
global_1 ──► psd_1 ──► psd_rms_1
global_1 ──► amplitude_1                                                                                  (opt-in)
```

**stack and refstack are siblings** — both children of `filter_N` (pass-through); the `stack_N → refstack_M` link is a *pairing* (which moving stacks are compared with which reference), not a data dependency of the REF itself. `db init --from-yaml` adds it when only `after: filter_N` is given.

**Mwcs lineage convention (A1)**: mwcs/stretching/wavelet jobs encode both parents in the lineage string: `…/stack_N/refstack_M/mwcs_1`. `lineage_names_mov` (strips `refstack_*`) resolves to the stack CCF folder; the full lineage resolves to the refstack REF folder.

**Mwcs job creation gate**: a mwcs job is only created when BOTH a Done `refstack_M` REF sentinel AND Done `stack_N` days exist for the pair — the join is performed in `propagate_mwcs_jobs_from_refstack_done`.

**Pass-through nodes**: `filter_N` and `global_N` appear in lineage strings but have **no worker scripts** and **no jobs**. They are purely parameter namespaces.

**Canonical category order** (from `get_workflow_order()` in `core/workflow.py`, fixed):
`global → preprocess → cc → psd → psd_rms → amplitude → filter → stack → refstack → mwcs → mwcs_dtt → mwcs_dtt_dvv → stretching → stretching_dvv → wavelet → wavelet_dtt → wavelet_dtt_dvv → spectro → spectro_dvv`

---

## 2. Package Layout & Import Paths

```
msnoise/
  __init__.py            # MSNoiseError, DBConfigNotFoundError, FatalError; re-exports connect
  api.py                 # Public API — re-exports msnoise.core.* (respects __all__)
  core/
    __init__.py          # Re-exports the submodules via * (respects each module's __all__)
    db.py                # connect, get_engine, read_db_inifile, get_logger
    log.py               # logging setup (one handler per process), start/end/job lines
    config.py            # get_config, update_config, create_config_set, get_params,
                         # get_merged_params_for_lineage, build_plot_outfile, lineage_to_plot_tag
    param_docs.py        # parameter metadata (unit, level, depends) from the config CSVs
    checks.py            # check_project(): cross-parameter rules (Issue objects)
                         #   ← msnoise config check, run_workflow, web interface
    actions.py           # shared actions behind CLI/web (reset --clear: step_output_dirs, …)
    progress.py          # progress snapshots and follow mode (run-workflow, web)
    stations.py          # stations, data sources, data availability, StationXML import, to_sds
    workflow.py          # jobs, lineages, batches, propagation, workflow graph, run_workflow_plan,
                         # compute_rolling_ref, drop_rows_without_ref, labels_for_days,
                         # resilient_worker, link scopes (lineage_allowed, set_link_scope)
    signal.py            # preprocessing helpers, whitening (whiten_ccf), WCT (prepare_ref_wct,
                         # apply_wct, xwt, compute_wct_dtt, smoothCFS), stacking (stack, PWS,
                         # tf-PWS, Wiener), PSD/RMS (psd_df_rms, ppsd_max_period)
    compute.py           # myCorr2, pcc_xcorr, whiten2, mwcs_windows, mwcs_dtt_fit,
                         # compute_wct_dtt_batch, build_wct_dtt_dataset, coda_lag_start
    io.py                # NetCDF readers/writers for every step; aggregate_dvv_pairs
    dvv_reconstruct.py   # rolling reference → dv/v series (operators, least squares, recursion)
    rotation.py          # CCF tensor rotation to R/T; rotation_config_issues
    preprocessing.py     # apply_preprocessing_to_stream, preprocess
    spectro.py           # ambient noise spectroscopy (df/f)
    amplitude.py         # band envelopes, RSAM/SSAM/DSAR/SARA, noise classes
    hvsr.py, peaks.py    # H/V from autocorrelations or PSDs; peak tracking
    qc.py                # window power / quality control
    tsa.py, tsa_circular.py  # time-series analysis of any result series (linear, circular)
    volume.py            # disk-volume estimates (new-jobs --init check)
    fdsn.py              # FDSN/EIDA data sources: build_client, fetch_raw_waveforms,
                         # fetch_and_preprocess
    project_io.py        # project archives (.tar.zst bundles, MANIFEST.json, params.yaml)
  msnoise_table_def.py   # declare_tables() → Config, Lineage, Job, DataSource, Station,
                         # DataAvailability, WorkflowStep, WorkflowLink, WorkflowLinkScope
  params.py              # MSNoiseParams (params.<category>.<name>), to/from YAML
  results.py             # MSNoiseResult (high-level result reader)
  project.py             # MSNoiseProject (live project, archive or MRP paper)
  papers.py              # MRP client (MSNoise Reproducible Papers registry)
  demo/                  # synthetic data + kernels wrappers for the benchmark notebooks; metrics.py (recovery scores)
  guide/                 # user documentation pages as docstrings (§18)
  plugins/               # stable import surface for plugins + plugin guide
  s00_installer.py       # msnoise db init
  s01_scan_archive.py    # scan_archive
  s02_new_jobs.py        # new_jobs; all propagate_* functions (see §6)
  s02_preprocessing.py   # preprocess worker
  s03_compute_no_rotation.py  # CC worker
  s04_stack_mov.py       # moving stacks
  s04_refstack.py  # reference stacks (fixed / rolling)
  s04_rotate.py          # msnoise cc rotate (R/T components from the stacked tensor)
  s05_compute_mwcs.py    # MWCS
  s06_compute_mwcs_dtt.py # MWCS dt/t
  s07_compute_dvv.py     # dv/v aggregate (mwcs_dtt_dvv / stretching_dvv / wavelet_dtt_dvv)
  s08_compute_wct.py     # wavelet coherence (+ fused dt/t)
  s09_compute_wct_dtt.py # wavelet dt/t
  s10_stretching.py      # stretching; stretch_mat_creation, stretching_measure
  s11_spectro.py         # spectroscopy df/f (+ spectro_dvv through s07)
  s20_psd_compute.py     # PSD (PPSD) — local or FDSN data sources
  s21_psd_compute_rms.py # PSD RMS
  s22_amplitude_compute.py # amplitude statistics per station
  config/                # one config_<category>.csv per workflow category
  plots/                 # one module per plot command; theme.py (plot themes)
  bugreport.py           # msnoise utils bugreport (secrets masked)
  scripts/msnoise.py     # Click CLI; entry point msnoise = scripts.msnoise:run
  msnoise_admin.py, web/ # web interface (msnoise admin): Flask app, views, live checks, previews
  test/                  # smoke + integration tests (pytest-order)
  unused/                # dead code kept for reference (not imported)
tests/                   # unit / regression tests (pytest)
doc/                     # Sphinx stubs, conf.py (generators, directives, llms.txt), _ext/ (flow charts,
                         # checks catalogue), notebooks (*.pct.py), core/ (one API page per module)
```

**The one universal entry point**: `from msnoise.api import connect` (or `from msnoise import connect`).
All other public symbols live in `msnoise.core.*` and are re-exported through `api.py`.
Each `core/*.py` module defines `__all__` — only listed names are exported through the star import.
Do NOT import ORM classes (`Job`, `Config`, etc.) from `api.py` — use `declare_tables()` instead (see §10).

---

## 3. Jobs — Two Distinct Concepts

### `Job` (ORM object, `msnoise_table_def.declare_tables().Job`)
SQLAlchemy mapped class. **Always call `declare_tables()` to get a fresh class** — do NOT use module-level imports like `from msnoise_table_def import Job` for DB queries, as multiple `declare_tables()` calls create different class objects. Use `schema = declare_tables(); Job = schema.Job`.

Key columns: `ref` (PK), `day`, `pair`, `flag` (T/I/D/F), `step_id` (FK→WorkflowStep), `lineage_id` (FK→Lineage), `jobtype` (= step_name, used as join key to WorkflowStep), `priority`, `lastmod`.

Key `@property` fields (derived from `workflow_step` relationship — require the relationship to be loaded):
- `job.config_category` → `workflow_step.category`
- `job.config_set_number` → `workflow_step.set_number`
- `job.step_name` → `workflow_step.step_name`
- `job.lineage` → resolves `lineage_id` → `lineage_str` via the `Lineage` FK

### Job flags lifecycle
```
T (Todo) → I (In Progress, claimed by worker) → D (Done)
                                              → F (Failed)
D → T  only allowed explicitly (reset) or by propagate_downstream (upstream changed)
```

`lastmod` = time of the **last flag change** (set by `massive_update_job`,
`bulk_upsert_jobs`, `update_job` only when the flag changes, `reset_jobs`).
Re-queue gates compare it with the upstream jobs (2026-12):

| Done job | queued again when |
|---|---|
| preprocess / psd | `new-jobs` finds new or modified files for its day (`update_job(force=True)`) |
| cc | its day was preprocessed in this batch (inline), or a station's preprocess is newer (`--after preprocess`, HPC) |
| stack | a CC of its day — or of an earlier day inside its longest `mov_stack` window — is newer |
| refstack (fixed) | a CC **inside `[ref_begin, ref_end]`** is newer; rolling: never |
| mwcs / stretching / wavelet | its stack day or its REF is newer; rolling REF: also a stack of an earlier day its reference uses (`_rolling_ref_reach`: next `\|ref_begin\|` rows of stack days, or days for time spans, +1 day) |
| *_dtt, psd_rms | their parent job is newer |
| *_dvv (DVV sentinel) | any parent Done (aggregates are cheap) |

Workers are wrapped by `@resilient_worker`: an exception in a batch marks
that batch's claimed jobs `F` and the worker continues with the next jobs.

### Special job types
- **Preprocess/PSD jobs**: `pair` = single station `"YA.UV05.00"`, `day` = date string
- **CC/stack/mwcs jobs**: `pair` = station pair `"YA.UV05.00:YA.UV06.00"`, `day` = date string
- **Refstack REF jobs**: `pair` = station pair, `day = "REF"` — sentinel, one per pair
- **DVV sentinel jobs**: `pair = "ALL"`, `day = "DVV"` — aggregation trigger, one per lineage

`is_next_job_for_step(db, "refstack")` specifically filters `day == "REF"`. All others filter `day != "REF"`.

---

## 4. Lineage — The Path Through the Graph

Every job carries a `lineage_id` FK → `Lineage(lineage_str)`. The string is a `/`-separated path of step names from root to the current step (inclusive):

```
preprocess_1
preprocess_1/cc_1
preprocess_1/cc_1/filter_1/stack_1         ← stack: sibling child of filter_1
preprocess_1/cc_1/filter_1/refstack_1      ← refstack: sibling child of filter_1 (REF sentinel jobs)
preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1   ← mwcs encodes BOTH parents (A1 convention)
preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1/mwcs_dtt_dvv_1
psd_1
psd_1/psd_rms_1                            ← psd_rms must include its own step name
```

**Deduplication**: multiple jobs share the same `Lineage` row. The `before_insert` event on `Job` resolves `lineage_str` → `lineage_id` via raw SQL (not ORM session) to avoid re-entrant flush.

**Key helpers in `core/workflow.py`**:
- `_get_or_create_lineage_id(session, str)` — 4-step lookup: identity_map → session.new → DB → INSERT
- `_lineage_id_for(session, str)` — read-only, returns None if not found
- `_lineage_str_from_id(session, id)` — reverse lookup, safe after session.commit() expiry
- `get_lineages_to_step_id(session, step_id)` — DFS returning all upstream paths to a step
- `resolve_lineage_ids(session, lids)` — batch-resolve a set of lineage_ids → `{id: str}` (used by propagators)

**Origin steps** (no upstream): `preprocess_N` and `psd_N` use `lineage = step.step_name` (e.g. `"psd_1"`). All downstream steps use the full path. `psd_rms_N` jobs must use `"psd_1/psd_rms_1"` — if only `"psd_1"` is stored, `get_next_lineage_batch` builds `MSNoiseParams` with layers `['global','psd']` and `params.psd_rms.*` raises `AttributeError`.

---

### Lineage-scoped links (2026-12)
- Links are step-to-step, so by default every link applies to every lineage reaching its `from_step` (2 stacks × 2 dt/t sets = 4 lineages).
- `WorkflowLinkScope` limits a link: `mwcs_1 → mwcs_dtt_1` only after `stack_1`. `core.workflow.lineage_allowed(names, get_link_scopes(db))` is the single rule; a scope on `filter_F → refstack_R` also applies to `…/filter_F/stack_S/refstack_R/…` lineages (the REF link is implicit there).
- Honoured in: `get_lineages_to_step_id` (also drops phantom paths: refstack→mwcs without a stack, REF paths through a stack), `bulk_upsert_jobs` (never inserts/bumps excluded lineages: covers every `propagate_*`), `MSNoiseResult.branches`, checks, YAML (`via:`), CLI `config link/links`, web Workflow page.
- `set_link_scope(..., prune=True)` deletes jobs on lineages it excludes (files stay).

## 5. Worker Script Pattern

Every worker script follows this canonical loop:

```python
while is_next_job_for_step(db, step_category="cc"):
    batch = get_next_lineage_batch(db, "cc", group_by="day_lineage")
    if batch is None:
        break
    # ... compute and write output files using batch["params"] ...
    massive_update_job(db, batch["jobs"], flag="D")
    if not batch["params"].global_.hpc:        # hpc=False: propagate inline
        propagate_downstream(db, batch)
```

`get_next_lineage_batch` returns a dict with:
- `jobs`, `step`, `pair`, `lineage_str`, `lineage_steps`
- `lineage_names` — full list including current step name
- `lineage_names_upstream` — `lineage_names[:-1]` (for output paths — excludes current step)
- `lineage_names_mov` — upstream with any `refstack_*` entries stripped (for reading MOV CCFs in mwcs/wct/stretching)
- `lineage_names_ref` — upstream with any `stack_*` entries stripped (for reading REF files via `xr_get_ref`; REF lives under `…/filter_N/refstack_M/_output/REF/`, not under `stack_N`)
- `days`, `refs`
- `step_params` — raw `AttribDict` for the current step's config set
- `params` — `MSNoiseParams` (access global config as `params.global_.hpc`)

**`group_by` parameter**:
- `"day_lineage"` — batch all pairs for a given day+lineage (preprocess, cc, psd)
- `"pair_lineage"` — batch all days for a given pair+lineage (stack, refstack, mwcs, stretching, wct)

**Logging** (`core/log.py`, stdlib `logging` under the `msnoise` logger):
- the worker's entry calls `get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)` (sets the level and the tag `<step> <pid>`), then `_log.start(logger, CATEGORY)` … `_log.end(logger, CATEGORY)`;
- `get_next_lineage_batch` logs the one INFO `job …` line per batch and counts jobs; `massive_update_job(..., "F")` counts failures;
- helpers call `get_logger(name)` without a level; job bookkeeping at DEBUG, per-window lines at `_log.TRACE`.

---

## 6. `propagate_downstream` — The Dispatch Table

After marking jobs Done in hpc=False mode, `propagate_downstream(session, batch)` fires.

### The cc → stack + refstack split (KEY DESIGN DECISION)

When cc completes, **two things happen simultaneously**:

1. **Stack T jobs** created per (pair, day) → mov stack computation
2. **Refstack REF sentinels** (`day="REF"`) created per pair × refstack_N → reference stack computation

Both are triggered by `propagate_downstream` on cc completion (or `--after cc`).

**Mwcs join gate**: a mwcs/stretching/wavelet job is only created when BOTH sides are Done:
- A Done `refstack_M` REF sentinel for the pair
- Done `stack_N` days for the pair

`propagate_mwcs_jobs_from_refstack_done` is called from BOTH stack completion AND refstack completion. It performs the cross-branch join: for each Done refstack REF, find sibling stack steps sharing the same cc/filter lineage prefix, then create mwcs jobs for all Done (stack_N × refstack_M × day) combinations.

The common observatory case (new days outside `ref_begin..ref_end`):
- Refstack REF job created at cc time → refstack runs → skips recomputation (no days in window) → marks Done → join fires → mwcs jobs created
- Stack jobs also Done by this point → mwcs starts immediately

### Full dispatch table

| Completed category | `s02_new_jobs.py` function | Notes |
|---|---|---|
| `preprocess` | `create_cc_jobs_from_preprocess` | Fan-out: 1 station → N pairs |
| `cc` | `propagate_stack_jobs_from_cc_done` + `propagate_refstack_jobs_from_cc_done` | Creates both stack T jobs AND refstack REF sentinels (siblings) |
| `stack` | `propagate_mwcs_jobs_from_refstack_done` | Join-gated via refstack (a dv/v step needs a reference) |
| `refstack` | `propagate_mwcs_jobs_from_refstack_done` | Join-gated: creates mwcs for all Done stack days × this REF |
| `mwcs_dtt`/`stretching`/`wavelet_dtt` | `propagate_dvv_jobs_from_dtt_done` | Creates `day="DVV", pair="ALL"` sentinel |
| `psd` | `propagate_psd_rms_jobs_from_psd_done` | Single-station passthrough |

### HPC mode (`hpc=Y`)

`propagate_downstream` is NOT called by workers. Operator runs `msnoise new-jobs --after X` manually. In hpc=False mode, `new-jobs --after X` still works as a reconciliation/safety pass (logs debug message + runs anyway).

---

## 7. The REF Sentinel — When It Computes vs Skips

`s04_refstack` checks on every REF job using `refstack_needs_recompute()` from `core/workflow.py`:

```python
if not refstack_is_rolling(params):
    if not refstack_needs_recompute(db, pair, batch["lineage_names_upstream"], params):
        # No Done stack days fall inside ref_begin..ref_end window.
        # Reference unchanged — mark Done without recomputation.
        mark_done(); propagate_downstream(); continue

# New data inside window (or rolling mode) — recompute reference
compute_ref_stack(); write_ref_file(); mark_done(); propagate_downstream()
```

`refstack_needs_recompute(session, pair, cc_lineage_prefix, params)` lives in `core/workflow.py`. It takes `batch["lineage_names_upstream"]` from the refstack worker — which now ends at `filter_N` (the pass-through above refstack). It queries ALL active `stack_N` steps whose lineage matches `cc_lineage_prefix/stack_N`, checks Done days for the pair, and returns `True` if any fall inside `[ref_begin, ref_end]`. Cross-branch lookup: refstack and stack are siblings, not parent/child.

**Rolling reference** (in code comments: "Mode B"; fixed reference: "Mode A"): `ref_begin` is negative (`"-5"` = 5 moving-stack windows, or a span like `"-5D"`). No REF file written; reference computed on-the-fly in MWCS/stretching/WCT. The rolling path marks Done and calls `propagate_downstream` immediately (in `hpc=False`) — downstream MWCS/stretching/wavelet jobs are created inline, not via `new-jobs --after refstack`.

---

## 8. Output File Paths

All output paths follow: `root / lineage_names_upstream / step_name / _output / ...`

`lineage_names_upstream` = `lineage_names[:-1]` (excludes current step). `step_name` = last element.

```
OUTPUT/preprocess_1/cc_1/filter_1/_output/daily/ZZ/YA.UV05.00_YA.UV06.00/2010-09-01.nc
       ─────────────────────────── ────────────
       lineage_names_upstream       step_name (= filter_1 for cc)

OUTPUT/...filter_1/stack_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc
OUTPUT/...filter_1/refstack_1/_output/REF/ZZ/YA.UV05.00_YA.UV06.00.nc     # REF: no stack_N (lineage_names_ref)
OUTPUT/...filter_1/stack_1/refstack_1/mwcs_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc

# PSD:
OUTPUT/psd_1/_output/daily/YA.UV05.00.HHZ/2010-09-01.nc
OUTPUT/psd_1/psd_rms_1/_output/YA.UV05.00.HHZ.nc

# DVV aggregates:
OUTPUT / upstream_lineage / dvv_step_name / _output / 1D_1D / dvv_CC_ZZ.nc
```

**Critical**: `get_dvv()` uses `_lineage_upstream_of(dvv_cat)` (not `_lineage_through`) to match the save path. PSD uses `lineage=[]` because it is a root step with no upstream folder.

---

## 9. Config & Params

Config lives in the unified `Config` table. One row per `(name, category, set_number)`. Global config has `category='global'`, `set_number=1`.

Key columns on `Config`: `name`, `category`, `set_number`, `value` (always string), `param_type` ('str'/'int'/'float'/'bool'), `default_value`, `description`, `possible_values` (slash-separated).

- `get_params(db)` → single-layer `MSNoiseParams`. Access `params.global_.hpc`, `params.global_.output_folder`, etc.
- `get_merged_params_for_lineage(db, orig_params, step_params, lineage)` → `(lineage, lineage_names, MSNoiseParams)`. Access: `params.global_` (underscore avoids Python keyword), `params.cc`, `params.mwcs` etc.
- `get_config_set_details(db, category, set_number, format="AttribDict")` → plain `AttribDict` for a single config set.

**`MSNoiseParams` access**:
- `params.global_.hpc` — global layer
- `params["stack"].mov_stack` — dict-style also works
- `params.category_layer` — the *current step's* layer (useful when the step name isn't known statically)
- `params.step_name` — name of the innermost step
- `params.lineage_names` — full list of step names in this lineage
- `params.categories` — list of all loaded category names
- `params.to_yaml(path)` / `MSNoiseParams.from_yaml(path)` — serialization

**NOT** `params.hpc` — that's `params.global_.hpc`.

**Auto bands** (`params.AUTO_BANDS`): an empty or 0 band in `mwcs`, `wavelet`, `wavelet_dtt`, `wavelet_dtt_dvv` takes the band of its parent (filter → mwcs/wavelet → wavelet_dtt → wavelet_dtt_dvv). `resolve_auto_bands` fills it at the end of `_build_msnoise_params`; `params._auto_bands` maps each filled key to its source. Workers always see numbers. `follow_filter_band` (core/actions.py) empties explicit bands; `add_frequency_band` keeps empty bands empty. Check `{cat}.band_fixed` (info) lists explicit bands that differ from the filter.

**Auto seconds** (`params.AUTO_SECONDS`): an empty (not 0) `mwcs_wlen`, `mwcs_step`, `mwcs_whiten_mute`, `dtt_width`, `dtt_ac_minlag`, `stretching_width`, `wct_width` = value at 0.1 Hz × 0.1 / freqmin of its band, with floors (`mwcs_wlen` ≥ 5/(fmax−fmin), `mwcs_step` = wlen/6, `dtt_width` ≥ 2.5 × wlen). `resolve_auto_seconds` runs after `resolve_auto_bands`; `params._auto_seconds` records it.

Config CSV files in `msnoise/config/config_<category>.csv` define defaults and the documentation of every parameter. Columns: `name`, `default`, `definition`, `type`, `possible_values`, `unit`, `level` (essential/advanced), `depends` (e.g. `mwcs_whiten=Y`). The docs render them as `confval` objects and with `.. msnoise-params::`.

**Two YAML schemas — do not confuse them**:

| Schema | Version field | Key format | Produced by | Consumed by |
|---|---|---|---|---|
| Per-lineage params | `msnoise_params_version: 1` | `filter:` | `MSNoiseParams.to_yaml()` | `MSNoiseParams.from_yaml()`, `MSNoiseResult` bundle |
| Project seed | `msnoise_project_version: 1` | `filter_1:`, `filter_2:` | hand-written / paper template / `msnoise db export-yaml` | `msnoise db init --from-yaml` |

**Project YAML format** (`msnoise_project_version: 1`):
- Keys are `category_N` (e.g. `filter_1`, `filter_2`). YAML order is preserved.
- Each entry may have an `after` field (string or list) naming parent `category_N` keys. One `WorkflowLink` row is created per `after` entry. Missing targets → warning, not error.
- Only overrides need to be listed; all other keys keep their CSV defaults.
- Unknown keys produce a warning (typo guard via `update_config` returning `None`).
- Optional top-level `data_sources:` list and `stations:` section (dict with `station_endpoint` URL, or explicit list matching the bundle provenance format).
- `station_endpoint` should use `level=response` so `import_stationxml` saves response files to `response_path` automatically.
- `create_project_from_yaml(session, yaml_path)` → `(created_steps, warnings)` — DB-free seed from YAML.
- `export_project_to_yaml(session, yaml_path, only_non_defaults=True)` → path — snapshot DB → YAML. Only non-default values written by default to keep the file minimal; `--all-values` writes everything.

**`_SKIP` keys** (not parsed as `category_N`): `msnoise_project_version`, `generated`, `description`, `data_sources`, `stations`.

**CLI config helpers** (`core/config.py`):
- `parse_config_key(key)` → `(category, set_number, name)`. Accepts `name` (global), `category.name` (set 1), `category.N.name` (explicit set).
- `_cast_config_value(name, value_str, param_type)` → validated string. Validates against `param_type` (`str/int/float/bool/eval`); normalises bools to `Y`/`N`. Raises `ValueError` with a clear message on bad input. Always call before `update_config()` in CLI code.

---

## 10. ORM Tables

All tables go through `declare_tables(prefix=None)` which returns a namespace object. **Never import ORM classes at module level for DB queries** — always:

```python
from msnoise.msnoise_table_def import declare_tables
schema = declare_tables()
Job = schema.Job
```

Exception: `core/workflow.py` uses a module-level `_schema = declare_tables()` to expose `WorkflowLink` and `Config` without repeating `declare_tables()` in every function. This is safe because `msnoise_table_def` itself calls `declare_tables()` at its own module level (line 685), so all calls in the same process return the same cached class objects.

| Table | Key columns |
|---|---|
| `Config` | `ref`, `name`, `category`, `set_number`, `value`, `param_type`, `default_value`, `description`, `possible_values` |
| `Lineage` | `lineage_id` (PK), `lineage_str` (unique) |
| `Job` | `ref` (PK), `day`, `pair`, `flag`, `step_id` (FK→WorkflowStep), `lineage_id` (FK→Lineage), `jobtype`, `priority`, `lastmod` |
| `DataSource` | `ref` (PK), `name` (unique), `uri`, `data_structure`, `auth_env`, `archive_format`, `network_code`, `channels` |
| `Station` | `ref` (PK), `net`, `sta`, `X`, `Y`, `altitude`, `coordinates`, `used`, `data_source_id` (FK→DataSource, nullable) |
| `DataAvailability` | `ref` (PK), `net`, `sta`, `loc`, `chan`, `path`, `file`, `starttime`, `endtime`, `data_source_id` |
| `WorkflowStep` | `step_id` (PK), `step_name` (unique), `category`, `set_number`, `description`, `is_active` |
| `WorkflowLink` | `link_id` (PK), `from_step_id`, `to_step_id`, `link_type`, `is_active` |
| `WorkflowLinkScope` | `scope_id` (PK), `link_id` → workflow_links, `step_id` → workflow_steps. A link with scope rows is used only by lineages containing one of those steps (OR). No rows = every lineage. Created by `db upgrade` on old projects (`create_all`). |

`WorkflowStep` has a `UniqueConstraint('category', 'set_number')` — one step per config set.
`Job` has `Index('job_index', 'day', 'pair', 'step_id', 'lineage_id', unique=True)`.

---

## 11. DataSource Abstraction

Every `Station` has an optional `data_source_id` FK. NULL → use `DataSource.ref=1` (project default, created by installer).

**URI schemes** (parsed by `fdsn.parse_datasource_scheme`):
- bare path or `sds:///path` → local SDS/BUD/IDDS/PDF archive
- `fdsn://http://...` → FDSN web service
- `eida://http://...` → EIDA routing client

**`core/fdsn.py` key functions**:
- `is_remote_source(uri)` → True if FDSN/EIDA scheme
- `build_client(ds)` → ObsPy `Client` or EIDA routing client from a `DataSource`
- `fetch_waveforms_bulk(client, bulk_request, retries=3)` → `Stream` (low-level, retry logic)
- `fetch_raw_waveforms(db, jobs, goal_day, params, t_start, t_end)` → raw `Stream` with no preprocessing. Used by `s20_psd_compute.py` because PPSD needs raw waveforms + handles its own response correction. Accepts optional time window overrides (PSD needs padding before midnight).
- `fetch_and_preprocess(db, jobs, goal_day, params, responses, loglevel)` → `(stream, done_jobs, failed_jobs)` — delegates fetch to `fetch_raw_waveforms`, then applies the full preprocessing pipeline
- `_write_raw_cache(stream, ...)` — caches raw waveforms when `fdsn_keep_raw=Y` (global config)

**`core/stations.py` key functions**:
- `resolve_data_source(db, station)` — returns effective DS (station override or default)
- `get_waveform_path(db, da)` — joins `DataSource.uri + da.path + da.file` (never use `os.path.join(da.path, da.file)` directly — it ignores the DataSource root)
- `read_waveforms_from_availability(db, da_records, t_start, t_end, logger)` → `Stream`. The canonical "DA records → waveforms" helper. Uses `get_waveform_path` internally.

**Station-to-source assignment**: `Station.data_source_id` (NULL = default
source 1); set with `msnoise station add … --source NAME`, the web UI, or
`import-stationxml --data-source-id`.

**PSD DataSource pattern** (mirrors preprocess step):
```python
ds = resolve_data_source(db, get_station(db, net, sta))
if is_remote_source(ds.uri):
    st = fetch_raw_waveforms(db, [job], goal_day, params, t_start=..., t_end=...)
else:
    da_records = get_data_availability(db, net=net, sta=sta, ...)
    st = read_waveforms_from_availability(db, da_records, t_start, t_end)
```

---

## 12. MSNoiseResult — xarray-Only Result Reader (v2.x)

`MSNoiseResult` (`results.py`) is the user-facing class for reading computed results. **All methods return xarray Dataset or DataArray objects** (no `format=` parameter). For pandas conversion, use the static helper `MSNoiseResult.to_dataframe(ds)`.

```python
# Construct from integer set IDs
r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                            stack=1, refstack=1, mwcs=1, mwcs_dtt=1,
                            mwcs_dtt_dvv=1)

# List all available result sets for a category
for r in MSNoiseResult.list(db, "mwcs_dtt"):
    print(r)

# Access results — all return xarray Dataset or DataArray
da = r.get_ccf(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_ref(pair="BE.UCC.00:BE.MEM.00", components="ZZ")
ds = r.get_mwcs(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_mwcs_dtt(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_stretching(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_wct(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_wct_dtt(pair="BE.UCC.00:BE.MEM.00", components="ZZ", mov_stack=("1D","1D"))
ds = r.get_psd(seed_id="BE.UCC..HHZ", day="2023-01-01")
ds = r.get_psd_rms(seed_id="BE.UCC..HHZ")

# Convert to pandas when needed (escape hatch for all steps)
df = MSNoiseResult.to_dataframe(ds)

# Export DVV with full provenance (NetCDF + YAML metadata)
written = r.export_dvv("output/")   # returns list of file paths

# Navigate branches
for branch in r.branches():   # other lineages reachable from same root
    print(branch)
```

**xarray-only API** (since v2.x): The `format=` parameter has been removed from all workflow step methods (CC, stack, ref, MWCS, stretching, WCT, DVV aggregates). All `get_*` methods return xarray Dataset or DataArray objects. For pandas users:

**Internal helpers**:
- `r._lineage_upstream_of(category)` — lineage list up to but NOT including `category`
- `r._lineage_through(category)` — lineage list including `category`
- `r._step_name_for(category)` — step_name string for a category in this lineage

**DVV path rule**: `get_dvv()` uses `_lineage_upstream_of(dvv_cat)` + step_name — NOT `_lineage_through`. Using `_lineage_through` produces a doubled path `...dvv_1/dvv_1/_output/...`.

---

## 13. DVV Aggregation (`aggregate_dvv_pairs`)

Called from `s07_compute_dvv.py`. Reads per-pair DTT/STR/WCT-DTT files and aggregates across pairs.

**Output variables** in the returned `xr.Dataset` (dim: `times`):
- Always: `mean`, `std`, `median`, `n_pairs`
- If `dvv_output_percent=Y`: values multiplied by 100 before aggregation
- If `dvv_weighted_mean=Y`: `weighted_mean`, `weighted_std` (weights = 1/err²)
- If `dvv_trimmed_mean=Y`: `trimmed_mean`, `trimmed_std` (pairs within `dvv_trim_limit` × scaled MAD of the median; no rejection below 5 pairs)
- If `dvv_percentiles` set (comma-separated floats): `q05`, `q25`, `q75`, `q95` etc.
- Per-pair series next to the aggregate (`get_dvv_pairs`); attribute `dvv_reference` says fixed / rolling reconstructed / rolling not reconstructed.

**Rolling reference**: with `refstack.ref_begin < 0` and `dvv_reconstruct=Y` (default) each pair's relative series is inverted to dv/v before aggregation (`core/dvv_reconstruct.py`, `dvv_reconstruct_smooth`, `dvv_reconstruct_anchor`; `deconvolve` also removes the moving-stack smoothing). The relative series is kept as `dvv_relative`.

**WCT-DTT variable names**: `DTT`, `ERR`, `COH` (uppercase) — written by `s09_compute_wct_dtt.py` and read by `_freq_average_wct` in `core/io.py`. Do not use lowercase `dtt/err/coh`.

**Sign convention**:
- MWCS: `dv/v = -1 * dt/t` (sign flip applied in aggregator)
- Stretching: `dv/v = stretching_factor - 1`
- Wavelet: `dv/v = -1 * wct_dt/t` (sign flip applied)

---

## 14. CLI — Key Commands

Entry point: `msnoise` (maps to `scripts/msnoise.py:run`).

**Job management**:
```sh
msnoise new-jobs                         # scan DA + create preprocess/cc/stack jobs
msnoise new-jobs --after psd             # propagate psd→psd_rms
msnoise reset cc_1                       # reset in-progress/failed cc_1 jobs to T
msnoise reset cc_1 --all                 # reset all cc_1 jobs to T (any flag)
msnoise reset cc --all                   # reset all cc_N steps (category mode)
msnoise reset cc_1 --all --downstream    # reset cc_1 + every downstream step
msnoise reset cc --all --downstream      # reset all cc_N + everything downstream
msnoise utils create-jobs preprocess --date 2026-03-28         # FDSN bypass
msnoise utils create-jobs psd --date-range START END --set-number 1
msnoise utils run-workflow                                     # run all steps in topo order
msnoise utils run-workflow -t 8                                # 8 parallel workers per step
msnoise utils run-workflow -t 8 --chunk-size 50               # + 50 pairs/day for CC/PSD
msnoise utils run-workflow --from stack                        # resume from stack onwards
msnoise utils run-workflow --until mwcs_dtt                    # stop after mwcs_dtt
msnoise utils run-workflow --dry-run                           # preview plan, don't execute
msnoise utils run-workflow --export-script run.sh              # write executable shell script
msnoise utils run-workflow --hpc                               # force HPC mode (inserts new-jobs --after)
msnoise utils run-workflow --on-failure continue               # keep going if a step fails
```

`msnoise reset` accepts either a step name (`cc_1`) or a category (`cc`). Category mode resets all active steps of that category. `--downstream` (`-d`) walks `WorkflowLink` from the seed step(s) and resets every reachable step in BFS order.

`msnoise utils run-workflow` discovers active steps from the DB, performs a topological sort (tie-broken by `_BUILTIN_WORKFLOW_ORDER`), and runs each category's worker in sequence. The `"cli"` key on each entry in `_BUILTIN_WORKFLOW_CHAINS` maps the category to its CLI command tokens. `--export-script` writes a standalone `.sh` file with all commands in order, suitable for HPC submission or sharing.

`utils create-jobs` (core: `create_day_jobs`) creates T jobs directly without scanning DataAvailability — essential when adding a new FDSN-sourced station. For local/SDS sources they only create jobs where DA records already exist.

**Compute workers**:
```sh
msnoise cc preprocess                    # preprocessing
msnoise cc compute-cc                    # cross-correlation
msnoise cc compute-cc --chunk-size 50   # claim 50 pairs/day (large networks, ≥50 stations)
msnoise -t 8 cc compute-cc --chunk-size 50  # 8 parallel workers × 50 pairs each
msnoise stats compute-psd --chunk-size 20  # claim 20 stations/day for PSD
msnoise cc stack                         # moving stack
msnoise cc refstack                # reference stack
msnoise cc dtt compute-mwcs             # MWCS
msnoise cc dtt compute-mwcs-dtt         # MWCS DTT
msnoise cc dtt dvv compute-mwcs-dtt-dvv # MWCS DVV aggregate
msnoise cc dtt compute-stretching       # Stretching
msnoise cc dtt dvv compute-stretching-dvv # Stretching DVV aggregate
msnoise cc dtt compute-wct              # Wavelet coherence
msnoise cc dtt compute-wct-dtt          # Wavelet DTT
msnoise cc dtt dvv compute-wavelet-dtt-dvv # WCT DVV aggregate
msnoise stats compute-psd                  # PSD
msnoise stats compute-psd-rms              # PSD RMS
msnoise -t 4 stats compute-psd             # parallel (4 workers)
```

**Configuration** (dot-notation, see §9):
```sh
# Read
msnoise config get output_folder             # global shorthand
msnoise config get cc.cc_sampling_rate       # category.name → set 1
msnoise config get mwcs.2.mwcs_wlen          # explicit set number

# Write (validates type before writing)
msnoise config set output_folder /data/output
msnoise config set cc.cc_sampling_rate 25
msnoise config set mwcs.2.mwcs_wlen 10

# Reset to default
msnoise config reset cc.cc_sampling_rate
msnoise config reset mwcs.2.mwcs_wlen

# List / inspect
msnoise config list                          # all categories, all sets
msnoise config list cc                       # all cc sets
msnoise config list mwcs.2                   # mwcs set 2 only
                                             # * marks non-default values

# Config set management
msnoise config create-set mwcs               # add a second mwcs set (wired in the workflow)
msnoise config delete-set mwcs 2
msnoise config list-sets
msnoise config copy-set mwcs 1 mwcs 2        # copy set 1 → set 2 (wired in the workflow)
msnoise config add-band 1.0 2.0              # new filter band with its whole dv/v branch
msnoise config check                         # cross-parameter checks (core/checks.py)
msnoise config explain mwcs.mwcs_wlen        # a parameter: meaning, default, unit, used by
msnoise config link mwcs_1 mwcs_dtt_1 --via stack_1   # lineage-scoped link
```

**Resetting**: `msnoise reset <step|category> [-a] [-d] [-r SQL] [--clear [-y]]` — `--clear` also deletes the outputs of the reset steps (after a change of time grid, or fixed ↔ rolling reference).

**Station management**:
```sh
msnoise utils import-stationxml inventory.xml          # import from file
msnoise utils import-stationxml https://fdsn.../query  # import from FDSN URL
msnoise utils import-stationxml inventory.xml --no-save  # skip saving to response_path
```

Saves inventory to ``response_path`` automatically so instrument correction is ready.

**DB utilities**:
```sh
msnoise db init                          # interactive project init
msnoise db init --from-yaml project.yaml # seed from project YAML (category_N + after + data_sources + stations)
msnoise db export-yaml project.yaml      # snapshot current DB → project YAML (only non-defaults)
msnoise db export-yaml project.yaml --all-values  # include all keys explicitly
msnoise db upgrade          # add new config params to existing DB (all categories)
msnoise db dump             # export DB to CSV
```

`--from-yaml` runs the full installer (schema creation, db.ini), then calls `create_project_from_yaml` which:
1. Creates one config set per `category_N` key (CSV defaults + YAML overrides).
2. Creates `WorkflowStep` + `WorkflowLink` rows from `after` declarations.
3. Inserts `DataSource` rows from the `data_sources:` list.
4. Populates stations: `station_endpoint` URL → `import_stationxml` (saves responses); explicit list → `update_station`.
Failures in step 4 are warnings, not errors (network may be unavailable at init time).

---

## 15. Testing

```sh
python -m pytest tests -q                      # unit / regression tests (~1 min)
python -m pytest msnoise/test/test_smoke.py    # lifecycle smoke tests (ordered; run on their own)
python -m pytest msnoise/test/tests.py
                                               # integration (needs test data, MSNOISE_DATA_DIR)
msnoise utils test --fast                      # same smoke suite from a project folder
```

Doc tests: `tests/test_docs.py` (every `msnoise …` command shown in docs exists,
`--help` links point to pages), `tests/test_flowchart.py` (flow charts).
Docs: `cd doc && sphinx-build -b html -D nbsphinx_execute=never . .build/html` (fast); without `-D nbsphinx_execute=never` the build runs the notebooks.

CI: full tests on Linux/macOS/Windows × Python 3.14, plus Python 3.13 on Linux (SPEC 0); docs built and published to
gh-pages (`/master/`, `/pr-<n>/`, `/<tag>/`, `/latest/`; domain from the `DOCS_DOMAIN`
repository variable); weekly link check.

---

## 16. Common Pitfalls

1. **`declare_tables()` class identity**: `Job` from one call ≠ `Job` from another Python object. Always `schema = declare_tables(); Job = schema.Job`. Module-level imports work IF the module is already cached (same process), but can fail across test sessions.

2. **Session cache staleness**: After commits from other sessions or `massive_update_job`, call `db.expire_all()` OR use a fresh `connect()` for subsequent queries. `bulk_insert_mappings` bypasses ORM events entirely — lineage strings must be resolved to IDs BEFORE the call.

3. **Re-queueing follows the gates of §3**: a Done stack job is re-queued only when a CC of a day inside its longest window is newer (`lastmod`), never for unrelated days; failed jobs are always retried. Propagation after a batch is scoped to the batch's days/pairs (O(batch), not O(project)).

4. **`propagate_downstream` is idempotent**: calling twice for the same batch is safe — existing T/I jobs are left unchanged; existing D/F jobs are bumped to T (upstream changed semantics).

5. **`new-jobs --after X` in hpc=False**: logs a debug message and runs anyway (reconciliation pass). Does NOT block. This preserves backward compatibility.

6. **`_lineage_through(cat)` vs `_lineage_upstream_of(cat)`**: DVV files are saved with `upstream` lineage + step_name. Use `_lineage_upstream_of(dvv_cat)` in `get_dvv()` to match the save path. Using `_lineage_through` produces a doubled path like `.../dvv_1/dvv_1/_output/...`.

7. **Preprocess→CC is a fan-out**: one preprocess job (`pair="YA.UV05.00"`) → multiple CC jobs (one per station pair). `propagate_downstream` handles this via `create_cc_jobs_from_preprocess`, NOT the generic pair×day loop. The generic loop would create CC jobs with single-station pairs (wrong).

8. **`days` and `pairs` in `propagate_downstream`**: always deduplicate with `dict.fromkeys()` before iterating. The `batch["days"]` list has one entry per job, so with `group_by="day_lineage"` (3 pairs × 1 day = 3 entries), all three have the same day.

9. **`params.category_layer`**: gives the config layer of the *innermost* (current) step in the MSNoiseParams. Useful in `aggregate_dvv_pairs` to access `dvv_quality_min`, `dvv_weighted_mean`, etc. without knowing the exact category name. Do NOT use it as a substitute for a missing layer (e.g. if `params.psd_rms` raises AttributeError, the lineage is wrong — fix the lineage, not the accessor).

10. **`job.config_category` / `job.config_set_number`**: these are `@property` fields that go through the `workflow_step` relationship. The relationship must be loaded (it is in normal worker flow, since `get_next_job_for_step` does a join). Do not access them on bare Job objects constructed without a session.

11. **DataAvailability paths**: never do `os.path.join(da.path, da.file)` directly — this ignores the DataSource root. Always use `get_waveform_path(db, da)` or `read_waveforms_from_availability(db, da_records, ...)`.

12. **No 1.x scaffolding**: 1.x commands and helpers are not kept as stubs or shims; `msnoise/guide/migration_1x.py` maps old to new.

13. **WCT-DTT variable names are uppercase**: `DTT`, `ERR`, `COH` (not `dtt`, `err`, `coh`). Test stubs must use uppercase or `xr_get_wct_dtt` will fail silently.

14. **Lazy dataset handle lifetime**: all `get_*` readers in `core/io.py` return lazy handles via `xr.open_dataset()`. Close with `ds.close()` once done to avoid leaking file handles in pair loops. **`xr_get_ccf` and `xr_get_ref` are also lazy** — the earlier eager-load assumption (that these files are write targets) was incorrect: `xr_save_ccf` is only called by s04 and `xr_get_ccf` only by s05/s08/s10 (disjoint steps, never concurrent). Workers that need numpy arrays call `.values` once, then let the handle be GC'd. `xr_get_ref` returns a `DataArray` directly (not a Dataset) — callers do `.values` on it, not `.REF.values`.

15. **`MSNoiseParams` (formerly `LayeredParams`)**: the params object is now named `MSNoiseParams` everywhere (``params.py``, ``core/config.py``, ``core/workflow.py``, etc.). If you see `LayeredParams` anywhere it is a stale reference — update it.

16. **Never import from `..api` inside `core/`**: `core/*.py` modules must import sibling modules directly (`from .workflow import X`, `from .signal import Y`). Importing via `..api` creates a circular dependency and was the root cause of the `get_step_successors` import failure. If a function in `workflow.py` needs another function from `workflow.py`, just call it directly — no import needed.

17. **`__all__` must include every public function**: when adding a new public function to any `core/*.py` module, add its name to that module's `__all__` list. Missing entries silently break the `from .core import *` chain in `api.py` and `core/__init__.py`.

18. **Workflow topology lives exclusively in `core/workflow.py`** — `msnoise_table_def.py` no longer contains `WORKFLOW_CHAINS` or `WORKFLOW_ORDER`. The single source of truth is `_BUILTIN_WORKFLOW_CHAINS` (enriched dict with `next_steps`, `is_entry_point`, `is_terminal`, `abbrev`, `display_name`, `level` per category) and `_BUILTIN_WORKFLOW_ORDER`. Prefer the accessors (they return copies):
    - `get_workflow_chains()` → full adjacency map
    - `get_workflow_order()` → canonical pipeline sort order
    - `get_step_abbrevs()` → `{category: short_tag}` for plot filenames
    - `get_category_display_info()` → ordered list of `{category, display_name, level}` for admin UI
    - `is_terminal_category(cat)` / `is_entry_category(cat)` → boolean helpers

19. **Workflow topology is fixed**: plugins add `msnoise plugin` commands (`msnoise.plugins.commands`) and config tables (`msnoise.plugins.table_def`) only; no workflow categories.

20. **`chunk_size` is a CLI-only parameter** (not a config CSV key): pass `--chunk-size N` to `msnoise cc compute` or `msnoise stats compute-psd`. It controls how many pairs (CC) or stations (PSD) a single worker claims per day. Default 0 = claim all (original behaviour). Only effective for `group_by="day_lineage"` steps. Do NOT add it to downstream steps (stack, MWCS, stretching) — those use `pair_lineage` and write to per-pair accumulated files where concurrent writes would corrupt data.

21. **Propagator shared helpers in `core/workflow.py`**: all `propagate_*` functions in `s02_new_jobs.py` use three shared utilities — do not inline these patterns again:
    - `query_active_steps(session, categories)` — returns active `WorkflowStep` rows for one or more category strings.
    - `resolve_lineage_ids(session, lids)` — batch `{lineage_id → lineage_str}` lookup (one query, no per-job round-trips).
    - `bulk_upsert_jobs(session, to_insert, to_bump_refs, now)` — bulk insert new jobs + chunked `UPDATE … WHERE ref IN (…)` for bumping, handles the 900-row SQLite limit automatically.

22. **`reset_jobs` accepts category names**: `reset_jobs(session, "cc")` resets all active steps in category `cc` (e.g. `cc_1`, `cc_2`). Pass a step name (`"cc_1"`) for single-step reset. `downstream=True` BFS-walks `WorkflowLink` from the seed and resets everything reachable. The function now returns the list of step names actually reset.

23. **`_BUILTIN_WORKFLOW_CHAINS` is the single source of truth for CLI commands**: the `"cli"` key on each chain entry maps the category to its `msnoise` sub-command token list (e.g. `["cc", "compute-cc"]`). `get_category_cli_command(category)` reads this key. Pass-through categories (``filter``, ``global``) use `"cli": None`.

---

## 17. Deferred Work & Accepted Technical Debt

*Items parked as of commit `aecca25`. Read this before starting a new session to avoid re-deciding things already decided.*

### Deferred — revisit before 2.0 release

**WCT fused mode** (`wct_compute_dtt=True`, default since `aecca25`): s08 now runs all downstream `wavelet_dtt_N` config sets inline and writes only DTT/ERR/COH — no intermediate WCT files. See `s08_compute_wct.py` docstring for storage comparison and multi-config details. Shared helpers `resolve_wct_lag_min`, `compute_wct_dtt_batch`, `build_wct_dtt_dataset` live in `core/compute.py`. **WCT sampling**: a log frequency grid with `wct_vpo` (8) frequencies per octave between `wct_freqmin` and `wct_freqmax`; `wct_nptsfreq` no longer exists (see config_wavelet.csv for the frequency-independence argument).

**Per-day MWCS/STR/WCT output files**: currently each step writes one `(pair, mov_stack, comp).nc` file accumulating all time steps. Switching to per-day files would enable `--chunk-size` parallelism for downstream steps, but requires reworking `MSNoiseResult` readers, user notebooks, and plot scripts. **Thomas is evaluating tradeoffs** — do not implement without explicit go-ahead.

**Plugin API**: `msnoise/plugins/__init__.py` is the stable import surface and holds the plugin guide (entry points, minimal structure). Still open: `msnoise utils check-plugins`.

**Documentation**: restructured 2026-12-16 after a reader walk-through (four personas) — see §18. Shelved: Plotly previews of the web interface embedded in the step pages (`msnoise/web/previews.py` runs without Flask), and a Pyodide playground.

**WCT defaults** were revised again (2026-12): `wct_nt` 0.25 (MATLAB), `wct_ns_octaves` 0.6, `wct_vpo` 8; see the `s08_compute_wct` docstring.

### Accepted technical debt (permanent or very long-term)

| Item | Reason |
|------|--------|
| `pandas` in `s02_new_jobs`, `s04_stack_mov`, `s04_refstack` | `pd.to_timedelta` / `pd.date_range` handle the full ISO 8601 / pandas offset string space. Stdlib replacement would be fragile for edge-case duration strings. |
| `s02_preprocessing.py` at top level | Contains the full preprocessing worker loop (~100 lines). Moving to `core/` would rename the CLI entrypoint. Fine as-is. |

---

## 18. Documentation in the code

The documentation lives in the Python files; `doc/*.rst` are stubs (`.. automodule::`) or generated. Conventions: `msnoise.guide.writing_docs` (rendered as "Writing the documentation").

- Step pages = step module docstrings, one template: purpose · Run · Parameters · Outputs · Check · How it works (equations from the code, citations from `doc/refs.bib`).
- Guides = `msnoise/guide/*.py` (docstring only); physics background = `msnoise.guide.physics`; glossary = `msnoise.guide.glossary`.
- Parameters: config CSVs → `confval` objects; `.. msnoise-params:: <category>` lists them; `|cat.name|` substitutions link to them.
- Flow charts: `# flow:` comments in the workers (`# flow: text`, `# flow: ? text` above if/for/while, `# flow: > module.function`), drawn by `.. msnoise-flow:: module.function` (`doc/_ext/msnoise_flowchart.py`). Keep them true when changing a worker: a misplaced comment fails `tests/test_flowchart.py`.
- Checks catalogue: `.. msnoise-checks::` reads `core/checks.py` (`doc/_ext/msnoise_checks_catalog.py`), stable issue codes.
- CLI reference: generated per command group from the click help; worker commands link to their page.
- Benchmarks: `doc/notebooks/nb_unit_*.pct.py` use `msnoise.demo` and the same kernels as the steps (known input → known output). MRP notebooks are not executed in CI (large downloads).

**Site structure** (sidebar = toctrees of `doc/index.rst`; `_PARTS` in `doc/conf.py` gives each part its colour in `doc/.static/vivid.css`):

| Part | Pages (guide module or rst) |
|---|---|
| Start here | Quickstart notebook, `installation`, `getting_started` (local + FDSN track), `migration_1x` (command and parameter maps, settings closest to 1.x), `using_ai` |
| Workflows | `workflow_*/` step pages (step module docstrings), `config_sets` (multi-branch), `web_interface`, `checks`, `recipes` (how-tos) |
| Choose & check | `choosing_parameters`, `choose_dvv_method.rst`, `result_quality.rst`, `troubleshooting` |
| Results & examples | notebooks gallery, `results`, plots, `tsa`, `project`, `share_project`, `papers.rst` |
| Understand | `concepts` (four ideas only), `physics`, `methods.rst` + `methods_*` (incl. `methods_whitening`, test data), `audit_chain`, benchmarks, comparison |
| Reference | config reference (generated), CLI (generated), API, `core/*.rst` (one page per module), `table_def`, `advanced` (parameter rules, link scopes, plugin lineage access), plugins, `glossary`, references |
| About | release notes, `reviewing_papers` (reporting checklist, 1.x defaults per version), contributors, `writing_docs` |

Rules: one place per fact, cross-reference elsewhere (`:ref:` labels, not copies); each step page ends its Parameters with the `msnoise reset <category> -a -d` line; the build writes `llms.txt` / `llms-full.txt` (`_write_llms_txt` in `doc/conf.py`). The build must stay free of warnings (`sphinx -b html -D nbsphinx_execute=never`).
