"""Guided actions shared by the CLI and the web interface.

Each action changes several config sets / workflow steps at once, the way a
user thinks about it ("add a frequency band"), instead of the raw
"create a set, create a step, link it" operations.
"""

# Parameters that hold the analysis band in each downstream category:
# (freqmin name, freqmax name)
BAND_PARAMS = {
    "filter": ("freqmin", "freqmax"),
    "mwcs": ("freqmin", "freqmax"),
    "wavelet": ("wct_freqmin", "wct_freqmax"),
    "wavelet_dtt": ("wct_dtt_freqmin", "wct_dtt_freqmax"),
    "wavelet_dtt_dvv": ("dvv_freqmin", "dvv_freqmax"),
}


def _downstream(session, step_id):
    """Steps reachable from *step_id* (excluded), and the links among them."""
    from ..msnoise_table_def import WorkflowLink
    links = session.query(WorkflowLink).all()
    nxt = {}
    for l in links:
        nxt.setdefault(l.from_step_id, []).append(l.to_step_id)
    seen, todo = set(), [step_id]
    while todo:
        s = todo.pop()
        for t in nxt.get(s, []):
            if t not in seen:
                seen.add(t)
                todo.append(t)
    sub = seen | {step_id}
    return seen, [l for l in links if l.from_step_id in sub and l.to_step_id in sub]


def add_frequency_band(session, freqmin, freqmax, from_filter=1):
    """Add a frequency band as a complete, independent processing branch.

    Copies ``filter_<from_filter>`` and every step downstream of it
    (stacks, reference, MWCS, stretching, wavelet, dv/v) into new config
    sets, sets the band parameters of the copies to *freqmin*–*freqmax*,
    and links the copies exactly like the originals. The existing branch
    is not touched.

    :returns: ``{old_step_name: new_step_name}``
    :raises ValueError: on a bad band or a missing filter step.
    """
    from ..msnoise_table_def import WorkflowStep, WorkflowLink
    from .config import copy_config_set, set_config_value
    from .workflow import create_workflow_step, create_workflow_link

    freqmin, freqmax = float(freqmin), float(freqmax)
    if not (0 < freqmin < freqmax):
        raise ValueError(f"Bad band {freqmin:g}–{freqmax:g} Hz: need 0 < freqmin < freqmax.")
    base = (session.query(WorkflowStep)
            .filter(WorkflowStep.category == "filter",
                    WorkflowStep.set_number == int(from_filter)).first())
    if base is None:
        raise ValueError(f"No workflow step filter_{from_filter}.")
    down_ids, links = _downstream(session, base.step_id)
    steps = {s.step_id: s for s in session.query(WorkflowStep).all()}
    to_copy = [base] + [steps[i] for i in sorted(down_ids)]

    mapping = {}      # old step_id -> new WorkflowStep
    names = {}
    try:
        for s in to_copy:
            n = copy_config_set(session, s.category, s.set_number)
            band = BAND_PARAMS.get(s.category)
            if band:
                set_config_value(session, s.category, n, band[0], str(freqmin), commit=False)
                set_config_value(session, s.category, n, band[1], str(freqmax), commit=False)
            new = create_workflow_step(session, f"{s.category}_{n}", s.category, n,
                                       description=f"{freqmin:g}–{freqmax:g} Hz branch "
                                                   f"(copy of {s.step_name})",
                                       validate=False)
            mapping[s.step_id] = new
            names[s.step_name] = new.step_name
        # links into the base filter (from cc steps) are mirrored as-is
        for l in session.query(WorkflowLink).filter(
                WorkflowLink.to_step_id == base.step_id).all():
            create_workflow_link(session, l.from_step_id,
                                 mapping[base.step_id].step_id, validate=False)
        for l in links:
            create_workflow_link(session, mapping[l.from_step_id].step_id,
                                 mapping[l.to_step_id].step_id, validate=False)
        session.commit()
    except Exception:
        session.rollback()
        raise
    return names
