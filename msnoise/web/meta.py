"""What each workflow step is, in words a user understands.

Used by the web interface to group steps, explain them and decide which
parameters are shown first ("essential") and which are folded ("advanced").
"""

# Sidebar groups, in run order
GROUPS = [
    ("setup", "Project"),
    ("prep", "Preprocessing"),
    ("cc", "Cross-correlation"),
    ("stack", "Stacking"),
    ("mwcs", "dv/v · MWCS"),
    ("stretching", "dv/v · Stretching"),
    ("wavelet", "dv/v · Wavelet"),
    ("psd", "Noise levels (PSD)"),
]

STEPS = {
    "global": dict(group="setup", order=0, icon="sliders", title="Project settings",
                   what="Processing period, output folder, response folder and "
                        "other settings shared by every step.",
                   essential=["startdate", "enddate", "output_folder", "response_path"]),
    "preprocess": dict(group="prep", order=10, icon="funnel", title="Preprocessing",
                       what="Reads the raw waveforms of each station and day, "
                            "merges and fills small gaps, removes the instrument "
                            "response (optional), high-passes, low-passes and "
                            "resamples everything to the common sampling rate.",
                       essential=["cc_sampling_rate", "preprocess_highpass",
                                  "preprocess_lowpass", "remove_response",
                                  "preprocess_components", "resampling_method"]),
    "cc": dict(group="cc", order=20, icon="intersect", title="Cross-correlation",
               what="Cuts each day into windows of corr_duration seconds, "
                    "normalises them (clipping, 1-bit, whitening) and "
                    "cross-correlates every station pair, up to ±maxlag "
                    "seconds. The daily correlations are the raw material of "
                    "every dv/v method. For R/T components compute all 9 Z/E/N "
                    "combinations and list the rotated ones in "
                    "rotation_components (then run msnoise cc rotate).",
               essential=["components_to_compute", "components_to_compute_single_station",
                          "maxlag", "corr_duration", "overlap", "winsorizing",
                          "whitening", "whitening_type", "cc_normalisation",
                          "keep_all", "keep_days"]),
    "filter": dict(group="cc", order=25, icon="soundwave", title="Frequency band",
                   what="One frequency band in which the correlations are "
                        "computed (bandpass, or whitening band). Each band is a "
                        "separate branch of the workflow. CC / SC / AC choose "
                        "inter-station, same-station cross-component and "
                        "autocorrelation pairs. A new band copies the filter and "
                        "every step after it: Workflow page, Add a frequency band.",
                   essential=["freqmin", "freqmax", "CC", "SC", "AC"]),
    "stack": dict(group="stack", order=30, icon="layers", title="Moving stacks",
                  what="Averages the daily (or per-window) correlations over "
                       "moving windows: ('5D','1D') = 5-day average every day. "
                       "Longer windows are smoother but blur fast changes. Each "
                       "entry of mov_stack gives its own dv/v curve.",
                  essential=["mov_stack", "stack_method"]),
    "refstack": dict(group="stack", order=35, icon="bullseye", title="Reference",
                     what="The reference correlation every moving stack is "
                          "compared with: the average over a fixed period "
                          "(dates), or a rolling average of the previous windows "
                          "(negative integers). It is built from the daily "
                          "correlations of the band and shared by the stacks "
                          "linked to it.",
                     essential=["ref_begin", "ref_end", "stack_method"]),
    "mwcs": dict(group="mwcs", order=40, icon="grid-3x2-gap", title="MWCS",
                 what="Moving-window cross-spectral analysis: in short windows "
                      "along the lag axis, measures the time delay between the "
                      "current and the reference correlation from the phase of "
                      "their cross-spectrum, in the freqmin–freqmax band.",
                 essential=["freqmin", "freqmax", "mwcs_wlen", "mwcs_step"]),
    "mwcs_dtt": dict(group="mwcs", order=41, icon="graph-up", title="MWCS dt/t",
                     what="Fits the delays measured by MWCS against lag time in "
                          "the coda window: the slope is dt/t = −dv/v.",
                     essential=["dtt_lag", "dtt_minlag", "dtt_width", "dtt_v",
                                "dtt_sides", "dtt_mincoh", "dtt_maxerr", "dtt_maxdtt"]),
    "mwcs_dtt_dvv": dict(group="mwcs", order=42, icon="activity", title="MWCS dv/v",
                         what="Combines the dv/v of all station pairs into network "
                              "curves (mean, weighted mean, trimmed mean, percentiles).",
                         essential=["dvv_output_percent", "dvv_weighted_mean",
                                    "dvv_trimmed_mean", "dvv_split_components",
                                    "dvv_split_pair_type", "dvv_quality_min"]),
    "stretching": dict(group="stretching", order=50, icon="arrows-expand-vertical",
                       title="Stretching",
                       what="Stretches the reference in time by up to ±stretching_max "
                            "and finds the stretch that best matches the current "
                            "correlation in the coda window: that stretch is dv/v.",
                       essential=["stretching_lag", "stretching_minlag",
                                  "stretching_width", "stretching_v",
                                  "stretching_sides", "stretching_max",
                                  "stretching_nsteps"]),
    "stretching_dvv": dict(group="stretching", order=51, icon="activity",
                           title="Stretching dv/v",
                           what="Network dv/v from the stretching of every pair.",
                           essential=["dvv_output_percent", "dvv_weighted_mean",
                                      "dvv_trimmed_mean", "dvv_quality_min"]),
    "wavelet": dict(group="wavelet", order=60, icon="water", title="Wavelet coherence",
                    what="Wavelet cross-spectrum of the current and the reference "
                         "correlation: time delay and coherence as a function of "
                         "lag and frequency. The slowest dv/v method: narrow the "
                         "band or the number of voices per octave to speed it up.",
                    essential=["wct_freqmin", "wct_freqmax", "wct_ns", "wct_nt",
                               "wct_vpo", "wct_compute_dtt"]),
    "wavelet_dtt": dict(group="wavelet", order=61, icon="graph-up", title="Wavelet dt/t",
                        what="Fits the wavelet delays against lag time, per "
                             "frequency, in a window of wct_codacycles periods.",
                        essential=["wct_dtt_freqmin", "wct_dtt_freqmax", "wct_lag",
                                   "wct_minlag", "wct_codacycles", "wct_sides",
                                   "wct_mincoh", "wct_maxdt"]),
    "wavelet_dtt_dvv": dict(group="wavelet", order=62, icon="activity",
                            title="Wavelet dv/v",
                            what="Network dv/v from the wavelet method, averaged over "
                                 "dvv_freqmin–dvv_freqmax.",
                            essential=["dvv_freqmin", "dvv_freqmax", "dvv_freq_agg",
                                       "dvv_output_percent", "dvv_weighted_mean",
                                       "dvv_trimmed_mean"]),
    "psd": dict(group="psd", order=70, icon="bar-chart-steps", title="PSD",
                what="Power spectral density of every station and hour "
                     "(McNamara & Buland method), to follow noise levels.",
                essential=["psd_components", "psd_ppsd_length", "psd_ppsd_period_limits"]),
    "psd_rms": dict(group="psd", order=71, icon="graph-down", title="PSD RMS",
                    what="Ground-motion RMS in frequency bands, from the PSDs.",
                    essential=["psd_rms_frequency_ranges", "psd_rms_type"]),
}

# indentation level on the Parameters page (position in the workflow tree)
DEPTH = {"global": 0, "preprocess": 1, "psd": 1, "psd_rms": 2, "cc": 2, "filter": 3,
         "stack": 4, "refstack": 4, "mwcs": 5, "mwcs_dtt": 6, "mwcs_dtt_dvv": 7,
         "stretching": 5, "stretching_dvv": 6, "wavelet": 5, "wavelet_dtt": 6,
         "wavelet_dtt_dvv": 7}

UNITS = {
    "cc_sampling_rate": "Hz", "preprocess_highpass": "Hz", "preprocess_lowpass": "Hz",
    "preprocess_max_gap": "s", "preprocess_taper_length": "s",
    "maxlag": "s", "corr_duration": "s", "ramn_window": "s", "pws_timegate": "s",
    "freqmin": "Hz", "freqmax": "Hz", "mwcs_wlen": "s", "mwcs_step": "s",
    "dtt_minlag": "s", "dtt_width": "s", "dtt_v": "km/s",
    "stretching_minlag": "s", "stretching_width": "s", "stretching_v": "km/s",
    "wct_freqmin": "Hz", "wct_freqmax": "Hz", "wct_dtt_freqmin": "Hz",
    "wct_dtt_freqmax": "Hz", "wct_minlag": "s", "wct_v": "km/s",
    "dvv_freqmin": "Hz", "dvv_freqmax": "Hz", "psd_ppsd_length": "s",
    "rotation_azimuth_single_station": "°",
}

DATE_PARAMS = {"startdate", "enddate"}


def step_info(category):
    """Display info (title, group, icon, text) of a step category."""
    return STEPS.get(category, dict(group="setup", order=99, icon="puzzle",
                                    title=category, what=""))


_DEFS = {}


def definition(category, name):
    """Current help text of a parameter, from the package CSV (the copy in
    the database is not refreshed by upgrades)."""
    import csv
    import os
    import re
    if category not in _DEFS:
        d = {}
        path = os.path.join(os.path.dirname(os.path.dirname(__file__)), "config",
                            f"config_{category}.csv")
        try:
            with open(path, newline="", encoding="utf-8") as f:
                for r in csv.DictReader(f):
                    d[r["name"]] = r.get("definition", "") or ""
        except OSError:
            pass
        _DEFS[category] = d
    txt = _DEFS[category].get(name)
    if txt is None:
        return None
    txt = re.sub(r"<[^>]+>", "", txt)
    return re.sub(r"`+([^`]+)`+", r"\1", txt).strip()
