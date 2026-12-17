"""MSNoise web interface: task-oriented pages on top of the core functions.

Every action here calls the same core function as the CLI
(``core.config.set_config_values``, ``core.checks.check_project``,
``core.actions.add_frequency_band``, ``core.workflow.reset_jobs`` …).
"""
import glob
import json
import logging
import math
import os
from collections import OrderedDict
from urllib.parse import urlsplit

from flask import (Blueprint, abort, flash, g, jsonify, redirect,
                   render_template, request, url_for)

from . import meta
from . import previews as pv
import contextlib

bp = Blueprint("web", __name__, template_folder="templates",
               static_folder="static", static_url_path="/ui-static")


# per-request database session

def db():
    """Request-scoped database session (closed after the request)."""
    if "msn_db" not in g:
        from ..core.db import connect
        g.msn_db = connect()
    return g.msn_db


@bp.teardown_app_request
def _close_db(exc=None):
    s = g.pop("msn_db", None)
    if s is not None:
        try:
            s.rollback()
        finally:
            s.close()


# helpers

def _steps():
    from ..msnoise_table_def import WorkflowStep
    return db().query(WorkflowStep).all()


def _step(step_name):
    from ..msnoise_table_def import WorkflowStep
    s = db().query(WorkflowStep).filter(WorkflowStep.step_name == step_name).first()
    if s is None:
        abort(404)
    return s


def _sidebar(counts=None):
    """Sidebar groups -> one row per step category, with its sets."""
    counts = counts or {}
    groups = OrderedDict((k, {"title": t, "cats": OrderedDict()}) for k, t in meta.GROUPS)
    for s in sorted(_steps(), key=lambda s: (meta.step_info(s.category)["order"],
                                              s.set_number or 0)):
        info = meta.step_info(s.category)
        grp = groups.setdefault(info["group"], {"title": info["group"], "cats": OrderedDict()})
        c = counts.get(s.step_name, {})
        state = ("fail" if c.get("F") else "todo" if (c.get("T") or c.get("I"))
                 else "done" if c.get("D") else "")
        cat = grp["cats"].setdefault(s.category, {"title": info["title"], "sets": []})
        cat["sets"].append({"name": s.step_name, "n": s.set_number,
                            "active": s.is_active, "state": state})
    out = []
    for k, v in groups.items():
        if not v["cats"]:
            continue
        cats = []
        for cat, d in v["cats"].items():
            states = {x["state"] for x in d["sets"]}
            d["state"] = ("fail" if "fail" in states else "todo" if "todo" in states
                          else "done" if "done" in states else "")
            d["names"] = [x["name"] for x in d["sets"]]
            cats.append(d)
        out.append((k, {"title": v["title"], "cats": cats}))
    return out


@bp.app_context_processor
def _inject():
    if not request.blueprint == "web":
        return {}
    try:
        from ..core.workflow import get_workflow_job_counts
        counts = get_workflow_job_counts(db(), by_step=True)
    except Exception:
        counts = {}
    failed = sum(v.get("F", 0) for v in counts.values()) if isinstance(counts, dict) else 0
    return {"sidebar": _sidebar(counts if isinstance(counts, dict) else {}),
            "n_failed": failed,
            "project_dir": os.path.basename(os.getcwd()),
            "msnoise_version": _version()}


def _version():
    try:
        from .. import __version__
        return __version__
    except Exception:
        return ""


def _params_for(step, overrides=None):
    """MSNoiseParams of one representative lineage ending at *step*.

    With the unsaved *overrides* applied (see core.checks.check_project).
    """
    from ..core.config import (get_params, get_merged_params_for_lineage,
                               cast_config_value)
    from ..core.workflow import get_lineages_to_step_id
    gp = get_params(db())
    for name, (raw, ptype) in (overrides or {}).get(("global", 1), {}).items():
        with contextlib.suppress(ValueError, SyntaxError, TypeError):
            gp.global_[name] = cast_config_value(raw, ptype)
    if step.category == "global":
        return gp, [step.step_name]
    paths = get_lineages_to_step_id(db(), step.step_id, include_self=True, max_paths=50)
    if not paths:
        return gp, [step.step_name]
    paths = sorted(paths, key=lambda pth: -sum(1 for x in pth if x.category == "stack"))
    # the lineage the step's jobs actually use, when it has jobs (a step
    # reached by two paths, e.g. stack_1 -> mwcs_1 and refstack_1 -> mwcs_1,
    # writes under the path of its jobs: the first path pointed elsewhere
    # and the results page found no dv/v)
    from ..msnoise_table_def import Job, Lineage
    row = (db().query(Lineage.lineage_str).join(Job, Job.lineage_id == Lineage.lineage_id)
           .filter(Job.step_id == step.step_id).first())
    if row:
        used = row[0].split("/")
        paths.sort(key=lambda pth: [x.step_name for x in pth
                                    if x.category != "global"] != used)
    _, names, p = get_merged_params_for_lineage(db(), gp, None, paths[0],
                                                overrides=overrides)
    return p, names


def band_label(step):
    """'0.1–1 Hz' for steps under a single filter, '' otherwise."""
    from ..core.workflow import get_lineages_to_step_id
    if step.category in ("global", "preprocess", "cc", "psd", "psd_rms", "amplitude"):
        return ""
    cache = g.setdefault("msn_band", {})
    if step.step_id in cache:
        return cache[step.step_id]
    try:
        if step.category == "filter":
            filters = {step.set_number}
        else:
            paths = get_lineages_to_step_id(db(), step.step_id, include_self=True,
                                            max_paths=50)
            filters = {x.set_number for pth in paths for x in pth if x.category == "filter"}
        lbl = ""
        if len(filters) == 1:
            n = filters.pop()
            rows = {r.name: r.value for r in _config_rows("filter", n)}
            lbl = f"{float(rows['freqmin']):g}–{float(rows['freqmax']):g} Hz"
        elif len(filters) > 1:
            lbl = f"{len(filters)} bands"
    except Exception:
        lbl = ""
    cache[step.step_id] = lbl
    return lbl


def _config_rows(category, set_number):
    from ..msnoise_table_def import Config
    return (db().query(Config).filter(Config.category == category,
                                      Config.set_number == set_number)
            .order_by(Config.ref).all())


def _field(row):
    from ..core.param_docs import level as _level, depends_text as _depends_text
    pv_ = [v.strip() for v in (row.possible_values or "").split("/") if v.strip()]
    kind = "text"
    if (row.param_type or "") == "bool":
        kind = "bool"
    elif pv_:
        kind = "select"
    elif row.param_type in ("float", "int"):
        kind = "number"
    elif row.name in meta.DATE_PARAMS:
        kind = "date"
    elif row.param_type == "eval":
        kind = "code"
    val = row.value if row.value is not None else ""
    return {"name": row.name, "value": val, "default": row.default_value or "",
            "changed": (row.value or "") != (row.default_value or ""),
            "help": meta.definition(row.category, row.name) or row.description or "",
            "unit": meta.unit(row.category, row.name),
            "kind": kind, "choices": pv_, "type": row.param_type,
            "essential": _level(row.category, row.name) == "essential",
            "used_when": _depends_text(row.category, row.name),
            "unused": None,
            "order": row.ref}


def _context(step, p, names):
    """Project data used by the previews of *step*."""
    from ..core.checks import _distances
    from ..msnoise_table_def import WorkflowStep, DataAvailability
    from ..core.actions import _downstream
    ctx = {}
    s = db()
    cat = step.category
    filters = []
    for f in s.query(WorkflowStep).filter(WorkflowStep.category == "filter").all():
        rows = {r.name: r.value for r in _config_rows("filter", f.set_number)}
        with contextlib.suppress(KeyError, TypeError, ValueError):
            filters.append((f.step_name, float(rows["freqmin"]), float(rows["freqmax"])))
    ctx["filters"] = filters
    if cat in ("mwcs_dtt", "stretching", "wavelet_dtt"):
        ctx["distances"] = _distances(s)
    if cat == "filter":
        down, _ = _downstream(s, step.step_id)
        bands = []
        for st in s.query(WorkflowStep).filter(WorkflowStep.step_id.in_(down)).all():
            from ..core.actions import BAND_PARAMS
            bp_ = BAND_PARAMS.get(st.category)
            if not bp_ or st.category == "filter":
                continue
            rows = {r.name: r.value for r in _config_rows(st.category, st.set_number)}
            try:
                a, b = float(rows[bp_[0]]), float(rows[bp_[1]])
            except (KeyError, TypeError, ValueError):
                continue
            col = pv.C["band2"]
            try:
                fa, fb = float(p.filter.freqmin), float(p.filter.freqmax)
                if a < fa * 0.999 or b > fb * 1.001:
                    col = pv.C["band3"]
            except Exception:  # noqa: S110 (best effort)
                pass
            bands.append((st.step_name, a, b, col))
        ctx["downstream_bands"] = bands
    if cat in ("global", "refstack", "preprocess", "psd", "psd_rms", "amplitude"):
        try:
            from sqlalchemy import func
            rows = (s.query(func.date(DataAvailability.starttime),
                            func.count(func.distinct(DataAvailability.sta)),
                            func.max(DataAvailability.samplerate))
                    .group_by(func.date(DataAvailability.starttime)).all())
            rows = sorted(r for r in rows if r[0] is not None)
            if rows:
                ctx["availability"] = ([str(r[0]) for r in rows], [int(r[1]) for r in rows])
                ctx["raw_sampling_rate"] = max(float(r[2] or 0) for r in rows)
        except Exception:  # noqa: S110 (best effort)
            pass
    if cat in ("mwcs", "mwcs_dtt", "stretching", "wavelet_dtt"):
        with contextlib.suppress(Exception):
            ctx["ref"] = pv.find_reference(p.global_.output_folder, names)
    if cat.endswith("_dvv"):
        ctx["dvv"] = _load_dvv(p, names)
    return ctx


def _load_dvv(p, names):
    try:
        import xarray as xr
        root = p.global_.output_folder
        files = sorted(glob.glob(os.path.join(root, *names, "_output", "*", "dvv_*.nc")))
        files = [f for f in files if not os.path.basename(f).startswith("dvv_pairs")]
        if not files:
            return None
        # show the most useful curves first: CC before SC/AC, ZZ then
        # rotated (R/T) components, then the rest
        def _rank(f):
            parts = os.path.basename(f)[4:-3].split("_")
            ptype, comp = (parts + ["", ""])[:2]
            return ({"CC": 0, "SC": 1, "AC": 2}.get(ptype, 3),
                    0 if comp == "ZZ" else 1 if ("R" in comp or "T" in comp) else 2,
                    f)
        files.sort(key=_rank)
        # every curve in percent: files may differ (dvv_output_percent);
        # stored as a fraction unless dvv_unit says percent
        series, unit = {}, "%"
        for fpath in files[:6]:
            with xr.open_dataset(fpath) as ds:
                var = "weighted_mean" if "weighted_mean" in ds else "mean"
                x = [str(t)[:19] for t in ds["times"].values]
                scale = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
                y = [None if v != v else float(v) * scale for v in ds[var].values]
                ms = os.path.basename(os.path.dirname(fpath))
                lbl = os.path.basename(fpath)[4:-3].replace("_", " ")
                series[f"{lbl} · {ms} · {var}"] = (x, y)
        return {"series": series, "unit": unit,
                "note": f"{len(files)} curve(s) on disk; first {len(series)} shown."}
    except Exception:
        return None


def _issues_for(step, issues, param_names=None):
    out = []
    for i in issues:
        if step.step_name in i.steps or (param_names and any(
                pp.split(".", 1)[-1] in param_names and pp.split(".", 1)[0] == step.category
                for pp in i.params)):
            out.append(i)
    return out


# pages

def _remote(uri):
    from ..core.fdsn import is_remote_source
    return is_remote_source(uri)


@bp.route("/")
def overview():
    """Home: getting-started checklist, project checks, job progress per step."""
    from ..core.checks import check_project
    from ..core.workflow import get_workflow_job_counts
    from ..msnoise_table_def import Station, DataSource, DataAvailability
    from sqlalchemy import func
    s = db()
    from ..core import volume as vol
    from ..core.config import get_params as _gp
    try:
        disk = vol.project_status(s, _gp(s).global_.output_folder)
    except Exception:
        disk = None
    try:
        issues = check_project(s, disk=disk or True)
    except Exception as e:
        issues = []
        flash(f"Checks failed: {e}", "danger")
    counts = get_workflow_job_counts(s, by_step=True) or {}
    steps = sorted(_steps(), key=lambda x: (meta.step_info(x.category)["order"], x.set_number or 0))
    progress = []
    for st in steps:
        c = counts.get(st.step_name, {}) if isinstance(counts, dict) else {}
        tot = sum(c.get(k, 0) for k in "TIDF")
        if st.category in ("global", "filter") and not tot:
            continue  # settings / pass-through steps have no jobs
        progress.append({"name": st.step_name, "band": band_label(st),
                         "title": meta.step_info(st.category)["title"],
                         "icon": meta.step_info(st.category)["icon"],
                         "T": c.get("T", 0), "I": c.get("I", 0), "D": c.get("D", 0),
                         "F": c.get("F", 0), "total": tot})
    da = s.query(func.min(DataAvailability.starttime), func.max(DataAvailability.endtime),
                 func.count(DataAvailability.ref)).first()
    summary = {
        "stations": s.query(Station).filter(Station.used == True).count(),  # noqa: E712
        "stations_all": s.query(Station).count(),
        "sources": s.query(DataSource).count(),
        "remote": bool(s.query(DataSource).count()) and all(
            _remote(x.uri or "") for x in s.query(DataSource).all()),
        "files": da[2] if da else 0,
        "data_start": str(da[0])[:10] if da and da[0] else None,
        "data_end": str(da[1])[:10] if da and da[1] else None,
    }
    from ..core.config import get_params
    gp = get_params(s).global_
    summary["startdate"], summary["enddate"] = gp.startdate, gp.enddate
    summary["output"] = gp.output_folder
    from ..core.actions import getting_started
    start = [(label, done, url_for("web.step_page", step_name="global_1")
              if label == "Choose the processing period" else
              "see Checks below" if label == "Fix the parameter problems" else cmd)
             for label, done, cmd in getting_started(s, issues)]
    return render_template("web/overview.html", issues=issues, progress=progress,
                           summary=summary, page="overview", start=start,
                           disk=disk, human=vol.human)


@bp.route("/step/<step_name>")
def step_page(step_name, posted=None, errors=None):
    """One step: what it does, its parameters (essential first), checks and previews. ``posted``/``errors`` re-render a rejected form with the user's values."""
    from ..core.checks import check_project
    step = _step(step_name)
    info = meta.step_info(step.category)
    fields = sorted((_field(r) for r in _config_rows(step.category, step.set_number)),
                    key=lambda f: (not f["essential"], f["order"]))
    overrides, n_changed = None, 0
    if posted is not None:  # failed save: keep what the user typed
        values, errors2 = _apply_form(step, posted)
        errors = errors or errors2
        overrides = _overrides(step, values)
        n_changed = len(values)
        for f in fields:
            if f["kind"] == "bool":
                f["value"] = "Y" if posted.get(f["name"]) in ("on", "Y", "true", "1") else "N"
            elif f["name"] in posted:
                f["value"] = posted.get(f["name"])
    # parameters with no effect for the current values (greyed; the page
    # script updates this while typing, from the same CSV rules)
    from ..core.param_docs import params as _pdocs, unused_params
    unused = unused_params(step.category, {f["name"]: f["value"] for f in fields})
    for f in fields:
        f["unused"] = unused.get(f["name"])
    rules = {n: {"type": d["type"], "default": d["default"], "depends": d["depends"]}
             for n, d in _pdocs(step.category).items()}
    p, names = _params_for(step, overrides)
    from ..params import AUTO_BANDS
    band_keys = {lo: par for cat, lo, hi, par, *_ in AUTO_BANDS if cat == step.category}
    band_keys.update({hi: par for cat, lo, hi, par, *_ in AUTO_BANDS if cat == step.category})
    follow = None       # None: no band here; True: follows; False: explicit
    if band_keys:
        follow = True
        for f in fields:
            if f["name"] in band_keys:
                if str(f["value"]).strip() in ("", "0", "0.0"):
                    try:
                        v = getattr(getattr(p, step.category), f["name"])
                    except AttributeError:
                        v = None
                    par = _step_of_cat(names, band_keys[f["name"]])
                    f["auto"] = (f"empty: {v:g} Hz, from {par}" if isinstance(v, (int, float))
                                 else f"empty: from {par}")
                else:
                    follow = False
    elif step.category == "filter":
        follow = "filter"
    from ..params import AUTO_SECONDS
    sec_keys = {k: (bcat, bk) for cat, k, _, bcat, bk in AUTO_SECONDS
                if cat == step.category}
    for f in fields:
        if f["name"] in sec_keys and str(f["value"]).strip() == "":
            try:
                v = getattr(getattr(p, step.category), f["name"])
            except AttributeError:
                v = None
            bcat, bk = sec_keys[f["name"]]
            f["auto"] = (f"empty: {v:g} s, scaled to {_step_of_cat(names, bcat)} {bk}"
                         if isinstance(v, (int, float)) else "empty: scaled to the band")
    try:
        issues = _issues_for(step, check_project(db(), overrides=overrides))
    except Exception:
        logging.getLogger("msnoise.web").exception("project checks failed")
        issues = []
    figs = pv.previews_for(step.category, p, _context(step, p, names))
    siblings = [(x.step_name, band_label(x)) for x in sorted(
        (x for x in _steps() if x.category == step.category), key=lambda x: x.set_number)]
    return render_template("web/step.html", step=step, info=info, fields=fields,
                           issues=issues, figs=figs, lineage=names, page="step:" + step_name,
                           siblings=siblings, errors=errors or {}, n_changed=n_changed,
                           band=band_label(step), param_rules=rules,
                           vol=_volume_change(None), follow=follow)


def _step_of_cat(names, cat):
    return next((n for n in names if n.rsplit("_", 1)[0] == cat), cat)


def _overrides(step, values):
    rows = {r.name: r for r in _config_rows(step.category, step.set_number)}
    return {(step.category, step.set_number):
            {k: (v, rows[k].param_type) for k, v in values.items() if k in rows}}


def _apply_form(step, form):
    """Validate the posted values; returns (values, field_errors)."""
    from ..core.config import _validate_config_row
    rows = {r.name: r for r in _config_rows(step.category, step.set_number)}
    values, errors = {}, {}
    for name, row in rows.items():
        if (row.param_type or "") == "bool":
            raw = "Y" if form.get(name) in ("on", "Y", "true", "1") else "N"
        elif name in form:
            raw = form.get(name)
        else:
            continue
        try:
            stored = _validate_config_row(row, raw)
        except ValueError as e:
            errors[name] = str(e)
            continue
        if stored != (row.value or ""):
            values[name] = raw
    return values, errors


@bp.route("/step/<step_name>/live", methods=["POST"])
def step_live(step_name):
    """Validate unsaved values and redraw checks + previews (nothing is saved)."""
    from ..core.checks import check_project
    step = _step(step_name)
    values, errors = _apply_form(step, request.form)
    ov = _overrides(step, values)
    p, names = _params_for(step, ov)
    issues = _issues_for(step, check_project(db(), overrides=ov), set(values) | set(errors))
    figs = pv.previews_for(step.category, p, _context(step, p, names))
    fields = [r.name for r in _config_rows(step.category, step.set_number)]
    return render_template("web/_live.html", issues=issues, figs=figs, errors=errors,
                           n_changed=len(values), step=step, oob=True,
                           all_fields=fields, vol=_volume_change(ov if values else None))


def _volume_change(ov):
    """Project volume and job rows, saved values against typed ones.

    With the saved values and, with unsaved *ov*, with them (step pages: what a
    change costs on disk).
    """
    from ..core import volume as vol
    try:
        now = vol.estimate(db())
        new = vol.estimate(db(), overrides=ov) if ov else None
    except Exception:
        return None
    return {"now": now, "new": new, "human": vol.human}


@bp.route("/step/<step_name>/save", methods=["POST"])
def step_save(step_name):
    """Validate and save a step's parameters; 400 with the form kept on errors."""
    from ..core.config import set_config_values
    step = _step(step_name)
    values, errors = _apply_form(step, request.form)
    if errors:
        flash(f"Nothing saved: {len(errors)} value(s) are not valid (in red below). "
              f"Your other edits are kept.", "danger")
        return step_page(step_name, posted=request.form, errors=errors), 400
    if not values:
        flash("Nothing changed.", "secondary")
        return redirect(url_for("web.step_page", step_name=step_name))
    try:
        changed = set_config_values(db(), step.category, step.set_number, values)
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.step_page", step_name=step_name))
    flash(f"Saved {len(changed)} parameter(s): {', '.join(changed)}. Results "
          f"already computed are not updated: reset this step to recompute.",
          "success")
    return redirect(url_for("web.step_page", step_name=step_name))



# parameters: every config set, indented like the workflow

@bp.route("/step/<step_name>/follow-band", methods=["POST"])
def step_follow_band(step_name):
    """Make this step's band (or, on a filter, every band of its branch)
    follow the parent band: the band parameters become empty."""
    from ..core.actions import follow_filter_band
    step = _step(step_name)
    try:
        changed = follow_filter_band(db(), [step.step_name])
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.step_page", step_name=step_name))
    if changed:
        cats = sorted({c.rsplit("_", 1)[0] for c in changed})
        flash(f"{', '.join(changed)} now follow{'s' if len(changed) == 1 else ''} "
              f"the filter band. To recompute: Jobs page, Recompute "
              f"{cats[0]} with downstream (msnoise reset {cats[0]} -a -d).", "success")
    else:
        flash("Every band already follows the filter.", "info")
    return redirect(url_for("web.step_page", step_name=step_name))


@bp.route("/parameters")
def parameters():
    """Every config set, indented as in the workflow, with changed values, checks and job counts."""
    from ..core.checks import check_project
    from ..core.workflow import get_workflow_job_counts
    from ..msnoise_table_def import Config
    s = db()
    try:
        issues = check_project(s)
    except Exception:
        logging.getLogger("msnoise.web").exception("project checks failed")
        issues = []
    counts = get_workflow_job_counts(s, by_step=True) or {}
    steps = {x.step_name: x for x in _steps()}
    sets = {}
    for c in s.query(Config).filter(Config.set_number.isnot(None)).all():
        d = sets.setdefault((c.category, c.set_number), {"n": 0, "changed": 0})
        d["n"] += 1
        if (c.value or "") != (c.default_value or ""):
            d["changed"] += 1
    rows = []
    for (cat, n), d in sorted(sets.items(), key=lambda kv: (
            meta.step_info(kv[0][0])["order"], kv[0][1] or 0)):
        name = f"{cat}_{n}"
        info = meta.step_info(cat)
        st = steps.get(name)
        c = counts.get(name, {}) if isinstance(counts, dict) else {}
        mine = [i for i in issues if name in i.steps]
        rows.append({"cat": cat, "n": n, "name": name, "title": info["title"],
                     "band": band_label(st) if st is not None else "",
                     "depth": meta.DEPTH.get(cat, 1), "group": info["group"],
                     "params": d["n"], "changed": d["changed"],
                     "has_step": st is not None, "active": bool(st and st.is_active),
                     "err": sum(1 for i in mine if i.level == "error"),
                     "warn": sum(1 for i in mine if i.level == "warning"),
                     "D": c.get("D", 0), "F": c.get("F", 0),
                     "T": c.get("T", 0) + c.get("I", 0),
                     "what": info.get("what", "")})
    return render_template("web/parameters.html", rows=rows, page="parameters")


@bp.route("/parameters/<category>/new", methods=["POST"])
def param_new(category):
    """New set with default values, wired next to set 1 (a filter goes to Add band)."""
    from ..core.config import create_config_set
    from ..core.workflow import add_step_like
    if category == "global":
        abort(400)
    if category == "filter":
        flash("A new frequency band copies the filter and every step after it: "
              "add it here.", "info")
        return redirect(url_for("web.workflow") + "#add-band")
    n = create_config_set(db(), category)
    if n is None:
        flash(f"Unknown step type {category!r}.", "danger")
        return redirect(url_for("web.parameters"))
    add_step_like(db(), category, n)
    flash(f"Created {category}_{n} with the default values, next to "
          f"{category}_1 in the workflow (same inputs and outputs).", "success")
    return redirect(url_for("web.step_page", step_name=f"{category}_{n}"))


@bp.route("/parameters/<category>/<int:n>/copy", methods=["POST"])
def param_copy(category, n):
    """Copy a set and wire the copy next to the original."""
    from ..core.config import copy_config_set
    from ..core.workflow import add_step_like
    if category == "global":
        abort(400)
    try:
        m = copy_config_set(db(), category, n)
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.parameters"))
    add_step_like(db(), category, m, like=f"{category}_{n}")
    flash(f"Copied {category}_{n} to {category}_{m}, next to it in the workflow "
          f"(same inputs and outputs). To process a new frequency band, use "
          f"Add a frequency band on the Workflow page instead.", "success")
    return redirect(url_for("web.step_page", step_name=f"{category}_{m}"))


@bp.route("/parameters/<category>/<int:n>/delete", methods=["POST"])
def param_delete(category, n):
    """Delete a set; with cascade its step, links, scopes and jobs (a filter: its whole band)."""
    from ..core.config import delete_config_set
    if category == "global":
        abort(400)
    try:
        if category == "filter" and request.form.get("cascade") == "1":
            # a band: the filter and the steps only it feeds
            from ..core.actions import remove_frequency_band
            gone = remove_frequency_band(db(), n)
            flash(f"Deleted the band of filter_{n}: {', '.join(gone)}. Result "
                  f"files on disk are kept.", "success")
            return redirect(url_for("web.parameters"))
        delete_config_set(db(), category, n,
                          cascade=request.form.get("cascade") == "1")
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.parameters"))
    flash(f"Deleted {category}_{n}.", "success")
    return redirect(url_for("web.parameters"))


@bp.route("/workflow")
def workflow():
    """Workflow graph by lanes (bands), with link scopes and the Add band form."""
    from ..msnoise_table_def import WorkflowLink
    from ..core.workflow import get_link_scopes, get_lineages_to_step_id
    steps = _steps()
    links = db().query(WorkflowLink).all()
    scopes = get_link_scopes(db())
    graph = _layout(steps, links, scopes)
    names = {s.step_id: s for s in steps}
    order = lambda s: (meta.step_info(s.category)["order"], s.set_number or 0)
    rows = []
    for l in links:
        a, b = names.get(l.from_step_id), names.get(l.to_step_id)
        if a is None or b is None or a.category in ("global",):
            continue
        up = {a.step_name}
        for pth in get_lineages_to_step_id(db(), a.step_id, apply_scopes=False):
            up |= {x.step_name for x in pth if x.category != "global"}
        cand = [x.step_name for x in sorted((names[i] for i in names
                                              if names[i].step_name in up), key=order)
                if x.category not in ("preprocess",) or len(up) > 1]
        rows.append({"a": a.step_name, "b": b.step_name, "ka": order(a), "kb": order(b),
                     "via": sorted(scopes.get((a.step_name, b.step_name), ())),
                     "cand": cand,
                     "pair": a.category == "stack" and b.category == "refstack"})
    rows.sort(key=lambda r: (r["ka"], r["kb"]))
    return render_template("web/workflow.html", graph=graph, links=rows, page="workflow")


@bp.route("/workflow/link-scope", methods=["POST"])
def link_scope():
    """Same as 'msnoise config link FROM TO --via …' (or --all)."""
    from ..core.workflow import set_link_scope
    a, b = request.form.get("from", ""), request.form.get("to", "")
    via = request.form.getlist("via")
    try:
        n = set_link_scope(db(), a, b, via)
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.workflow") + "#links")
    flash(f"{a} → {b}: " + (f"only after {' or '.join(via)}." if via else "every lineage.")
          + (f" {n} job(s) on lineages it now excludes were deleted (files kept)." if n else ""),
          "success")
    return redirect(url_for("web.workflow") + "#links")


def _layout(steps, links, scopes=None):
    scopes = scopes or {}
    """Layered layout (column = depth in the DAG) for an SVG drawing."""
    byid = {s.step_id: s for s in steps}
    parents = {s.step_id: [] for s in steps}
    for l in links:
        if l.to_step_id in parents and l.from_step_id in byid:
            parents[l.to_step_id].append(l.from_step_id)
    depth = {}

    def d(i, seen=()):
        if i in depth:
            return depth[i]
        if i in seen:
            return 0
        ps = parents.get(i, [])
        depth[i] = 0 if not ps else 1 + max(d(p, seen + (i,)) for p in ps)
        return depth[i]
    for s in steps:
        d(s.step_id)
    bands = {s.step_id: band_label(s) for s in steps}
    # one lane per frequency band: sort each column by the band of its filter
    fset = {}
    for s in steps:
        if s.category == "filter":
            fset[bands[s.step_id]] = s.set_number

    def lane(s):
        b = bands[s.step_id]
        if s.category in ("psd", "psd_rms", "amplitude"):
            return (2, 0)
        return (1, fset.get(b, 0)) if b else (0, 0)
    cols = {}
    for s in sorted(steps, key=lambda s: (lane(s), meta.step_info(s.category)["order"],
                                          s.set_number or 0)):
        cols.setdefault(depth[s.step_id], []).append(s)
    W, H, dx, dy = 158, 54, 186, 68
    nodes, pos = [], {}
    for c, col in sorted(cols.items()):
        for r, s in enumerate(col):
            x, y = 20 + c * dx, 20 + r * dy
            pos[s.step_id] = (x, y)
            info = meta.step_info(s.category)
            nodes.append({"x": x, "y": y, "w": W, "h": H, "name": s.step_name,
                          "title": info["title"], "group": info["group"],
                          "active": s.is_active, "band": bands[s.step_id]})
    edges = []
    for l in links:
        if l.from_step_id in pos and l.to_step_id in pos:
            (x1, y1), (x2, y2) = pos[l.from_step_id], pos[l.to_step_id]
            a, b = byid[l.from_step_id], byid[l.to_step_id]
            via = sorted(scopes.get((a.step_name, b.step_name), ()))
            edges.append({"x1": x1 + W, "y1": y1 + H / 2, "x2": x2, "y2": y2 + H / 2,
                          "via": via,
                          "pair": a.category == "stack" and b.category == "refstack",
                          "title": f"{a.step_name} → {b.step_name}"
                                   + (f" (only after {' or '.join(via)})" if via else "")})
    width = 40 + (max(cols) + 1) * dx if cols else 400
    height = 40 + max(len(c) for c in cols.values()) * dy if cols else 200
    return {"nodes": nodes, "edges": edges, "width": width, "height": height}


@bp.route("/workflow/add-band", methods=["POST"])
def add_band():
    """Add a frequency band (filter and the steps after it)."""
    from ..core.actions import add_frequency_band
    try:
        names = add_frequency_band(db(), request.form["freqmin"], request.form["freqmax"],
                                   int(request.form.get("from_filter", 1)))
    except (ValueError, KeyError) as e:
        flash(f"Could not add the band: {e}", "danger")
        return redirect(url_for("web.workflow"))
    flash(f"New band {request.form['freqmin']}–{request.form['freqmax']} Hz: "
          f"{', '.join(names.values())}. The cross-correlation step applies the "
          f"filters, so it must run again to fill the new band: Jobs → "
          f"Cross-correlation → Recompute (the existing bands are recomputed too).",
          "success")
    return redirect(url_for("web.workflow"))


@bp.route("/jobs")
def jobs():
    """Job counts per step, retry failed/stuck, recompute (+ downstream)."""
    from ..core.workflow import get_workflow_job_counts
    from ..msnoise_table_def import Job, WorkflowStep, Lineage
    s = db()
    counts = get_workflow_job_counts(s, by_step=True) or {}
    steps = sorted(_steps(), key=lambda x: (meta.step_info(x.category)["order"], x.set_number or 0))
    flag = request.args.get("flag", "F")
    step_name = request.args.get("step")
    q = (s.query(Job, WorkflowStep.step_name, Lineage.lineage_str)
         .join(WorkflowStep, Job.step_id == WorkflowStep.step_id)
         .outerjoin(Lineage, Job.lineage_id == Lineage.lineage_id))
    if flag in ("T", "I", "D", "F"):
        q = q.filter(Job.flag == flag)
    if step_name:
        q = q.filter(WorkflowStep.step_name == step_name)
    rows = q.order_by(Job.lastmod.desc()).limit(200).all()
    from ..core.actions import _downstream
    down = {}
    for st in steps:
        ids, _ = _downstream(s, st.step_id)
        down[st.step_name] = (len(ids), sum(sum(counts.get(x.step_name, {}).values())
                                            for x in steps if x.step_id in ids))
    steps = [st for st in steps if sum(counts.get(st.step_name, {}).values())
             or st.category not in ("global", "filter")]
    return render_template("web/jobs.html", counts=counts, steps=steps, rows=rows, down=down,
                           flag=flag, step_name=step_name, page="jobs")


@bp.route("/jobs/reset/<step_name>", methods=["POST"])
def jobs_reset(step_name):
    """Same as 'msnoise reset <step> [-a] [-d]'."""
    from ..core.workflow import reset_jobs
    step = _step(step_name)
    which = request.form.get("which", "failed")
    down = request.form.get("downstream") == "1"
    try:
        reset_jobs(db(), step.step_name, alljobs=(which == "all"), downstream=down,
                   reset_i=True)
        db().commit()
        flash(f"Reset {'all' if which == 'all' else 'failed and stuck'} jobs of "
              f"{step_name}{' and downstream' if down else ''}. Run the workflow "
              f"to recompute.", "success")
    except Exception as e:
        flash(f"Reset failed: {e}", "danger")
    # back to the page of this site the form was on, never another host
    ref = urlsplit(request.referrer or "")
    back = (ref.path + ("?" + ref.query if ref.query else "")
            if ref.netloc in ("", request.host) and ref.path.startswith("/") else "")
    return redirect(back or url_for("web.jobs"))


@bp.route("/data")
def data():
    """Data sources, stations and data availability."""
    from ..msnoise_table_def import Station, DataSource
    s = db()
    stations = s.query(Station).order_by(Station.net, Station.sta).all()
    sources = s.query(DataSource).all()
    pts = [{"lon": st.X, "lat": st.Y, "name": f"{st.net}.{st.sta}", "used": bool(st.used)}
           for st in stations if st.X is not None and st.Y is not None]
    fig = None
    if pts:
        fig = {"data": [
            {"x": [p["lon"] for p in pts if p["used"]], "y": [p["lat"] for p in pts if p["used"]],
             "text": [p["name"] for p in pts if p["used"]], "mode": "markers+text",
             "textposition": "top center", "name": "used",
             "marker": {"symbol": "triangle-up", "size": 13, "color": pv.C["main"]}},
            {"x": [p["lon"] for p in pts if not p["used"]], "y": [p["lat"] for p in pts if not p["used"]],
             "text": [p["name"] for p in pts if not p["used"]], "mode": "markers+text",
             "textposition": "top center", "name": "not used",
             "marker": {"symbol": "triangle-up", "size": 11, "color": pv.C["muted"]}}],
            "layout": {"height": 420, "margin": {"l": 50, "r": 10, "t": 10, "b": 40},
                       "xaxis": {"title": {"text": "Longitude (°)"}},
                       "yaxis": {"title": {"text": "Latitude (°)"}, "scaleanchor": "x",
                                 "scaleratio": 1.0 / max(0.2, __import__("math").cos(
                                     __import__("math").radians(sum(p["lat"] for p in pts) / len(pts))))},
                       "hovermode": "closest", "legend": {"orientation": "h"}}}
    gstep = next((x for x in _steps() if x.category == "global"), None)
    avail = None
    if gstep is not None:
        p, names = _params_for(gstep)
        avail = pv.previews_for("global", p, _context(gstep, p, names))
    from ..msnoise_table_def import DataAvailability
    from sqlalchemy import func
    nda = {f"{n}.{st}": c for n, st, c in s.query(
        DataAvailability.net, DataAvailability.sta, func.count()).group_by(
        DataAvailability.net, DataAvailability.sta).all()}
    nsrc = {}
    for st in stations:
        nsrc[st.data_source_id or 1] = nsrc.get(st.data_source_id or 1, 0) + 1
    return render_template("web/data.html", stations=stations, sources=sources,
                           fig=fig, avail=avail, nda=nda, nsrc=nsrc,
                           structures=_structures(), page="data")


def _structures():
    from ..core.stations import ARCHIVE_STRUCTURES
    return list(ARCHIVE_STRUCTURES)


_RESCAN = ("Next: rescan the archive and create the jobs "
           "(Overview page, or msnoise scan-archive --init then msnoise new-jobs).")


def _source(ref):
    from ..core.stations import get_data_source
    ds = get_data_source(db(), id=ref)
    if ds is None:
        abort(404)
    return ds


def _source_fields(form):
    keys = {"name": "name", "uri": "uri", "data_structure": "data_structure",
            "auth_env": "auth_env", "network_code": "network_code",
            "channels": "channels"}
    return {k: form.get(f, "").strip() for f, k in keys.items() if f in form}


@bp.route("/data/source/add", methods=["POST"])
def source_add():
    """Add a data source."""
    from ..core.stations import add_data_source, update_data_source
    f = _source_fields(request.form)
    try:
        if not f.get("name"):
            raise ValueError("Give the data source a name.")
        ds = add_data_source(db(), f["name"], uri=f.get("uri", ""),
                             data_structure=f.get("data_structure") or "SDS",
                             auth_env=f.get("auth_env") or "MSNOISE")
        extra = {k: f[k] for k in ("network_code", "channels") if f.get(k)}
        if extra:
            update_data_source(db(), ds.ref, **extra)
    except ValueError as e:
        db().rollback()
        flash(str(e), "danger")
        return redirect(url_for("web.data") + "#sources")
    flash(f"Added data source {ds.name!r} (id {ds.ref}). Assign stations to "
          f"it in the station list.", "success")
    return redirect(url_for("web.data") + "#sources")


@bp.route("/data/source/<int:ref>/save", methods=["POST"])
def source_save(ref):
    """Change a data source."""
    import os
    from ..core.stations import update_data_source, validate_data_source
    ds = _source(ref)
    f = _source_fields(request.form)
    if not f.get("name"):
        f.pop("name", None)
    try:
        validate_data_source(uri=f.get("uri", ds.uri),
                             data_structure=f.get("data_structure", ds.data_structure))
        update_data_source(db(), ds.ref, **f)
    except ValueError as e:
        db().rollback()
        flash(str(e), "danger")
        return redirect(url_for("web.data") + "#sources")
    msg = f"Saved data source {ds.name!r}. {_RESCAN}"
    uri = f.get("uri", "")
    if uri and "://" not in uri and not os.path.isdir(uri):
        flash(f"{uri} is not an existing folder on this machine.", "warning")
    flash(msg, "success")
    return redirect(url_for("web.data") + "#sources")


@bp.route("/data/source/<int:ref>/delete", methods=["POST"])
def source_delete(ref):
    """Delete a data source no station uses."""
    from ..core.stations import remove_data_source
    ds = _source(ref)
    try:
        remove_data_source(db(), ds)
    except ValueError as e:
        db().rollback()
        flash(str(e), "danger")
    else:
        flash(f"Removed data source {ds.name!r}.", "success")
    return redirect(url_for("web.data") + "#sources")


_STATION_FORM = ("used", "loc", "chan", "x", "y", "altitude", "coordinates", "source")


def _station_form(form, checkbox_used=True):
    out = {k: form.get(k, "") for k in _STATION_FORM if k in form}
    if checkbox_used:
        out["used"] = "Y" if form.get("used") else "N"
    return out


@bp.route("/data/station/add", methods=["POST"])
def station_add():
    """Add a station by hand."""
    from ..core.stations import add_station
    f = _station_form(request.form)
    try:
        st = add_station(db(), request.form.get("code", ""), x=f.get("x", 0),
                         y=f.get("y", 0), altitude=f.get("altitude", 0),
                         coordinates=f.get("coordinates", "DEG"),
                         used=f["used"], loc=f.get("loc"), chan=f.get("chan"),
                         source=f.get("source", ""))
    except ValueError as e:
        db().rollback()
        flash(str(e), "danger")
        return redirect(url_for("web.data") + "#stations")
    flash(f"Added {st.net}.{st.sta}. {_RESCAN}", "success")
    return redirect(url_for("web.data") + "#stations")


def _station(ref):
    from ..msnoise_table_def import Station
    st = db().query(Station).filter(Station.ref == ref).first()
    if st is None:
        abort(404)
    return st


@bp.route("/data/station/<int:ref>/save", methods=["POST"])
def station_save(ref):
    """Change one station (coordinates, used, channels, data source)."""
    from ..core.stations import set_stations
    st = _station(ref)
    before = (st.used, st.used_location_codes, st.used_channel_names,
              st.data_source_id)
    try:
        set_stations(db(), [st], _station_form(request.form))
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.data") + "#stations")
    after = (st.used, st.used_location_codes, st.used_channel_names,
             st.data_source_id)
    flash(f"Saved {st.net}.{st.sta}." + (f" {_RESCAN}" if after != before and st.used
                                          else ""), "success")
    return redirect(url_for("web.data") + "#stations")


@bp.route("/data/stations/used", methods=["POST"])
def stations_used():
    """Set used = Y/N on the stations matching a NET.STA pattern."""
    from ..core.stations import match_stations, set_stations
    pattern = request.form.get("pattern", "").strip() or "*"
    stas = match_stations(db(), [pattern])
    if not stas:
        flash(f"No station matches {pattern!r}.", "warning")
        return redirect(url_for("web.data") + "#stations")
    used = request.form.get("used", "Y")
    try:
        set_stations(db(), stas, {"used": used})
    except ValueError as e:
        flash(str(e), "danger")
        return redirect(url_for("web.data") + "#stations")
    flash(f"{len(stas)} station(s) set to used={used}."
          + (f" {_RESCAN}" if used == "Y" else " Unused stations get no new "
             "jobs; their results are kept."), "success")
    return redirect(url_for("web.data") + "#stations")


@bp.route("/data/station/<int:ref>/delete", methods=["POST"])
def station_delete(ref):
    """Delete a station (with its data availability only if asked)."""
    from ..core.stations import remove_stations
    st = _station(ref)
    name = f"{st.net}.{st.sta}"
    try:
        remove_stations(db(), [st], force=request.form.get("force") == "1")
    except ValueError as e:
        flash(str(e), "danger")
    else:
        flash(f"Removed {name}. Its jobs and results are kept.", "success")
    return redirect(url_for("web.data") + "#stations")


@bp.route("/data/import-stationxml", methods=["POST"])
def stationxml_import():
    """Create or update stations from a StationXML file or FDSN station URL."""
    import os
    import tempfile
    from ..core.stations import import_stationxml, station_value
    up = request.files.get("file")
    url = request.form.get("url", "").strip()
    tmp = None
    try:
        src = station_value(db(), "source", request.form.get("source", ""))
        if up and up.filename:
            fd, tmp = tempfile.mkstemp(suffix=".xml")
            os.close(fd)
            up.save(tmp)
            target = tmp
        elif url:
            target = url
        else:
            raise ValueError("Give a StationXML file or a station web-service URL.")
        created, updated, saved = import_stationxml(db(), target, data_source_id=src)
    except Exception as e:  # noqa: BLE001 - parsing or network errors go to the user
        db().rollback()
        flash(f"Import failed: {e}", "danger")
        return redirect(url_for("web.data") + "#import")
    finally:
        if tmp and os.path.exists(tmp):
            os.remove(tmp)
    flash(f"StationXML imported: {created} new station(s), {updated} "
          f"updated" + (f"; responses saved to {saved}" if saved else "")
          + f". {_RESCAN}", "success")
    return redirect(url_for("web.data") + "#stations")


def _project_yaml(all_values=False):
    """The project as ``msnoise db export-yaml`` writes it (text)."""
    import tempfile
    from ..core.config import export_project_to_yaml
    with tempfile.TemporaryDirectory() as d:
        fn = export_project_to_yaml(db(), os.path.join(d, "project.yaml"),
                                    only_non_defaults=not all_values)
        with open(fn) as f:
            return f.read()


@bp.route("/volume")
def volume_sim():
    """What-if: outputs and jobs for another number of stations or days.

    With the current parameters (overview card).
    """
    from ..core import volume as vol
    def _int(k):
        try:
            return max(0, int(request.args.get(k, "")))
        except ValueError:
            return None
    n, d = _int("stations"), _int("days")
    est = vol.estimate(db(), n_stations=n, days=d)
    return render_template("web/_volume_sim.html", est=est, human=vol.human)


@bp.route("/yaml")
def project_yaml():
    """The project YAML (``msnoise db export-yaml``): view and download."""
    all_values = request.args.get("all") == "1"
    return render_template("web/yaml.html", text=_project_yaml(all_values),
                           all_values=all_values, page="parameters")


@bp.route("/project.yaml")
def project_yaml_download():
    """Download of the project YAML (``?all=1``: every value)."""
    from flask import Response
    text = _project_yaml(request.args.get("all") == "1")
    return Response(text, mimetype="application/x-yaml", headers={
        "Content-Disposition": "attachment; filename=project.yaml"})


@bp.route("/results")
def results():
    """Network dv/v of every dv/v step, marked when not up to date."""
    out = []
    for st in sorted(_steps(), key=lambda x: (meta.step_info(x.category)["order"], x.set_number or 0)):
        if not st.category.endswith("_dvv"):
            continue
        p, names = _params_for(st)
        figs = pv.previews_for(st.category, p, {"dvv": _load_dvv(p, names)})
        out.append((st, figs, _pending_upstream(st)))
    return render_template("web/results.html", blocks=out, page="results")


def _pending_upstream(step):
    """Jobs still to do / failed in *step* and every step before it.

    The curves shown are then from an earlier run.
    """
    from sqlalchemy import func
    from ..msnoise_table_def import Job, WorkflowLink
    prev = {}
    for l in db().query(WorkflowLink).all():
        prev.setdefault(l.to_step_id, []).append(l.from_step_id)
    seen, todo = {step.step_id}, [step.step_id]
    while todo:
        for f in prev.get(todo.pop(), []):
            if f not in seen:
                seen.add(f)
                todo.append(f)
    rows = dict(db().query(Job.flag, func.count(Job.ref))
                .filter(Job.step_id.in_(seen), Job.flag.in_(("T", "I", "F")))
                .group_by(Job.flag).all())
    return {"todo": rows.get("T", 0) + rows.get("I", 0), "failed": rows.get("F", 0)}


@bp.route("/api/check")
def api_check():
    """Project checks as JSON (same as ``msnoise config check --json``)."""
    from ..core.checks import check_project
    return jsonify([i.as_dict() for i in check_project(db())])


def _compact(o):
    """Round floats to 5 significant digits: previews stay small."""
    if isinstance(o, float):
        # NaN and ±inf: null (JSON.parse rejects NaN and Infinity)
        return float(f"{o:.5g}") if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _compact(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_compact(v) for v in o]
    return o


@bp.app_template_filter("tojson_fig")
def tojson_fig(fig):
    """Jinja filter: Plotly figure dict → compact JSON."""
    return json.dumps(_compact({"data": fig.get("data", []),
                                "layout": fig.get("layout", {})}),
                      default=str, separators=(",", ":"))


def register(app):
    """Attach the web interface to *app* (:mod:`msnoise.msnoise_admin`)."""
    app.register_blueprint(bp)
