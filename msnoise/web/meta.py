"""What each workflow step is, in words a user understands.

Used by the web interface to group and explain steps. Which parameters are
shown first ("essential") or folded ("advanced"), and
their units, come from the config CSVs (:mod:`msnoise.core.param_docs`).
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
    ("spectro", "df/f · Spectroscopy"),
    ("psd", "Single-station statistics"),
]

STEPS = {
    "global": dict(group="setup", order=0, icon="sliders", title="Project settings",
                   what="Processing period, output folder, response folder and "
                        "other settings shared by every step."),
    "preprocess": dict(group="prep", order=10, icon="funnel", title="Preprocessing",
                       what="Reads the raw waveforms of each station and day, "
                            "merges and fills small gaps, removes the instrument "
                            "response (optional), high-passes, low-passes and "
                            "resamples everything to the common sampling rate."),
    "cc": dict(group="cc", order=20, icon="intersect", title="Cross-correlation",
               what="Cuts each day into windows of corr_duration seconds, "
                    "normalises them (clipping, 1-bit, whitening) and "
                    "cross-correlates every station pair, up to ±maxlag "
                    "seconds. The daily correlations are the raw material of "
                    "every dv/v method. For R/T components compute all 9 Z/E/N "
                    "combinations and list the rotated ones in "
                    "rotation_components (then run msnoise cc rotate)."),
    "filter": dict(group="cc", order=25, icon="soundwave", title="Frequency band",
                   what="One frequency band in which the correlations are "
                        "computed (bandpass, or whitening band). Each band is a "
                        "separate branch of the workflow. CC / SC / AC choose "
                        "inter-station, same-station cross-component and "
                        "autocorrelation pairs. A new band copies the filter and "
                        "every step after it: Workflow page, Add a frequency band."),
    "stack": dict(group="stack", order=30, icon="layers", title="Moving stacks",
                  what="Averages the daily (or per-window) correlations over "
                       "moving windows: ('5D','1D') = 5-day average every day. "
                       "Longer windows are smoother but blur fast changes. Each "
                       "entry of mov_stack gives its own dv/v curve."),
    "refstack": dict(group="stack", order=35, icon="bullseye", title="Reference",
                     what="The reference correlation every moving stack is "
                          "compared with: the average over a fixed period "
                          "(dates), or a rolling average of the previous windows "
                          "(negative integers). It is built from the daily "
                          "correlations of the band and shared by the stacks "
                          "linked to it."),
    "mwcs": dict(group="mwcs", order=40, icon="grid-3x2-gap", title="MWCS",
                 what="Moving-window cross-spectral analysis: in short windows "
                      "along the lag axis, measures the time delay between the "
                      "current and the reference correlation from the phase of "
                      "their cross-spectrum, in the freqmin–freqmax band."),
    "mwcs_dtt": dict(group="mwcs", order=41, icon="graph-up", title="MWCS dt/t",
                     what="Fits the delays measured by MWCS against lag time in "
                          "the coda window: the slope is dt/t = −dv/v."),
    "mwcs_dtt_dvv": dict(group="mwcs", order=42, icon="activity", title="MWCS dv/v",
                         what="Combines the dv/v of all station pairs into network "
                              "curves (mean, weighted mean, trimmed mean, percentiles)."),
    "stretching": dict(group="stretching", order=50, icon="arrows-expand-vertical",
                       title="Stretching",
                       what="Stretches the reference in time by up to ±stretching_max "
                            "and finds the stretch that best matches the current "
                            "correlation in the coda window: that stretch is dv/v."),
    "stretching_dvv": dict(group="stretching", order=51, icon="activity",
                           title="Stretching dv/v",
                           what="Network dv/v from the stretching of every pair."),
    "wavelet": dict(group="wavelet", order=60, icon="water", title="Wavelet coherence",
                    what="Wavelet cross-spectrum of the current and the reference "
                         "correlation: time delay and coherence as a function of "
                         "lag and frequency. The slowest dv/v method: narrow the "
                         "band or the number of voices per octave to speed it up."),
    "wavelet_dtt": dict(group="wavelet", order=61, icon="graph-up", title="Wavelet dt/t",
                        what="Fits the wavelet delays against lag time, per "
                             "frequency, in a lag window of wct_width seconds (at least wct_codacycles periods)."),
    "wavelet_dtt_dvv": dict(group="wavelet", order=62, icon="activity",
                            title="Wavelet dv/v",
                            what="Network dv/v from the wavelet method, averaged over "
                                 "dvv_freqmin–dvv_freqmax."),
    "spectro": dict(group="spectro", order=65, icon="soundwave", title="Spectroscopy",
                    what="Splits the amplitude spectrum of each moving stack into a "
                         "smooth part (source) and fluctuations (scattering), and "
                         "finds the frequency stretch of the reference fluctuations "
                         "that best matches: df/f = dv/v. Opt-in."),
    "spectro_dvv": dict(group="spectro", order=66, icon="activity", title="Spectroscopy dv/v",
                        what="Network df/f from the spectroscopy of every pair."),
    "psd": dict(group="psd", order=70, icon="bar-chart-steps", title="PSD",
                what="Power spectral density of every station and hour "
                     "(McNamara & Buland method), to follow noise levels."),
    "psd_rms": dict(group="psd", order=71, icon="graph-down", title="PSD RMS",
                    what="Ground-motion RMS in frequency bands, from the PSDs."),
    "amplitude": dict(group="psd", order=72, icon="soundwave", title="Amplitude",
                      what="Band envelopes (RSAM, DSAR, SARA) and amplitude "
                           "distributions with noise classes (Groos & Ritter "
                           "2009), from the raw data. Opt-in."),
}

# indentation level on the Parameters page (position in the workflow tree)
DEPTH = {"global": 0, "preprocess": 1, "psd": 1, "psd_rms": 2, "amplitude": 1, "cc": 2, "filter": 3,
         "stack": 4, "refstack": 4, "mwcs": 5, "mwcs_dtt": 6, "mwcs_dtt_dvv": 7,
         "stretching": 5, "stretching_dvv": 6, "wavelet": 5, "wavelet_dtt": 6,
         "wavelet_dtt_dvv": 7, "spectro": 5, "spectro_dvv": 6}

def unit(category, name):
    """Unit of a parameter (from the config CSV)."""
    from ..core.param_docs import unit as _unit
    return _unit(category, name)

DATE_PARAMS = {"startdate", "enddate"}


def step_info(category):
    """Display info (title, group, icon, text) of a step category."""
    return STEPS.get(category, dict(group="setup", order=99, icon="puzzle",
                                    title=category, what=""))


def definition(category, name):
    """Help text of a parameter, from the package CSV.

    The copy in the database is not refreshed by upgrades.
    """
    from ..core.param_docs import param_doc, plain
    d = param_doc(category, name)
    return plain(d["definition"]) if d else None
