# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.1
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
r"""
# Tutorial 2: stacking, and why more windows give a better CCF

A correlation of 30 minutes of noise is mostly noise. Averaging many of
them (stacking) keeps what they share, the waves between the stations, and
averages the rest away. This tutorial shows the law behind it, then measures
it on real data, and compares the linear stack with the phase-weighted ones
(`pws`, `tfpws`).

1. **Synthetic**: the $\sqrt{N}$ law, what phase-weighted stacking does
   to it, and the three stack methods against a known answer.
2. **Real records** (Ridgecrest 2019, 14 days before the M6.4, 30-minute
   windows): how fast the CCF converges, and which stack gets there first.

Parameters: `stack.stack_method`, `refstack.stack_method`,
`stack.pws_timegate`, `stack.pws_power`. Section 1b is the benchmark of the
`stack` and `refstack` steps (a known answer); the [reference
step](../workflow_ccf/006c_refstack.rst) gives the equations.
"""

# %%
import os
import tempfile
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from msnoise.core.signal import stack
from msnoise.demo import synth

warnings.simplefilter("ignore")
plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
FS = 20.0
rng = np.random.default_rng(7)

# %% [markdown]
r"""
## 1 · The √N law

Each window gives the Green's function $G$ plus noise $n_j$ that changes from
window to window: $d_j = G + n_j$, with $\mathrm{SNR}_1 = \sigma_G/\sigma_n$
for one window. The linear stack of $N$ windows keeps $G$ and divides the
noise by $\sqrt{N}$:

$$
\mathrm{SNR}_N = \sqrt{N}\,\mathrm{SNR}_1, \qquad
r(N) = \mathrm{corr}(s_N, G) = \frac{1}{\sqrt{1 + 1/(N\,\mathrm{SNR}_1^2)}} .
$$

So a CCF four times longer is twice as clean; and $r(N)$, the correlation
with the converged function, says how many windows are needed: $r = 0.9$
needs $N \approx 4/\mathrm{SNR}_1^2$.
"""

# %%
taxis = synth.lag_axis(maxlag=60.0, fs=FS)
G = synth.greens_function(taxis, band=(0.5, 2.0), distance=20.0, velocity=3.0, decay=15.0, seed=1)
snr1 = 0.1
def noise(k):
    """Noise of window k: band-limited, scaled so that one window has SNR snr1."""
    unit = synth.band_noise(taxis.size, FS, (0.5, 2.0), seed=1000 + k)
    return G.std() / snr1 * unit
W = np.array([G + noise(k) for k in range(2000)])
Ns = np.unique(np.logspace(0, np.log10(2000), 25).astype(int))
r_lin, r_pws = [], []
for n in Ns:
    linear = W[:n].mean(0)
    r_lin.append(np.corrcoef(linear, G)[0, 1])
    if n == 1:                                     # a phase-weighted stack needs ≥ 2 windows
        r_pws.append(np.nan)
        continue
    pws = stack(W[:n], "pws", pws_timegate=10.0, pws_power=2, goal_sampling_rate=FS)
    r_pws.append(np.corrcoef(pws, G)[0, 1])
theory = 1 / np.sqrt(1 + 1 / (Ns * snr1 ** 2))
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].semilogx(Ns, r_lin, "o", label="linear stack")
ax[0].semilogx(Ns, r_pws, "s", ms=4, label="pws")
ax[0].semilogx(Ns, theory, "k-", lw=1, label="theory, $1/\\sqrt{1+1/(N\\,\\mathrm{SNR}_1^2)}$")
ax[0].set(xlabel="N windows", ylabel="corr(stack, G)", title=f"one window: SNR {snr1}")
ax[0].legend(fontsize=8)
for n, c, offset in ((10, "0.6", 4), (100, "tab:blue", 2), (1000, "k", 0)):
    s = W[:n].mean(0)
    ax[1].plot(taxis, s / np.abs(s).max() + offset, color=c, lw=0.7, label=f"N = {n}")
ax[1].set(xlim=(-40, 40), xlabel="lag (s)", yticks=[], title="linear stacks")
ax[1].legend(fontsize=8)
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
**Phase-weighted stacking** multiplies the linear stack by the coherence of
the instantaneous phases, $c(t)^\nu$ (Schimmel and Paulssen, 1997). Where the
windows agree, $c \approx 1$; where they hold only noise, $c$ is small. It
suppresses the noise faster than $\sqrt{N}$ *but also changes the waveform*:
amplitudes are multiplied by a factor that depends on $N$ and on the noise.
For dv/v that matters: a waveform that changes with the number of windows
stacked is not a stable reference.
"""

# %%
amp = {}
for name, fn in (("linear", lambda X: X.mean(0)),
                 ("pws", lambda X: stack(X, "pws", pws_timegate=10.0, pws_power=2, goal_sampling_rate=FS))):
    amp[name] = [np.abs(fn(W[:n])[(np.abs(taxis) > 5) & (np.abs(taxis) < 9)]).max() /
                 np.abs(G[(np.abs(taxis) > 5) & (np.abs(taxis) < 9)]).max() for n in Ns[2:]]
fig, ax = plt.subplots(figsize=(6, 3.5))
for name, v in amp.items():
    ax.semilogx(Ns[2:], v, "o-", ms=3, label=name)
ax.axhline(1, color="k", lw=0.8)
ax.set(xlabel="N windows", ylabel="direct-wave amplitude / truth")
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
The linear stack overshoots for small $N$ (the noise adds to the peak) and
settles on the true amplitude. The pws amplitude drops to a few percent of the
truth and stays there: with a one-window SNR of 0.1 the phases of single
windows barely agree, so $c(t)$ converges to a small number, not to 1. The
waveform shape is fine (correlation above), the amplitude is not.
"""

# %% [markdown]
r"""
## 1b · Linear, pws and tfpws against a known answer

$N$ CCFs = the same Green's function + independent noise (SNR 0.5 each, in
the coda window 10–50 s). The stack should look like the Green's function:
its SNR (coda against the noise-only lags beyond 90 s) and the correlation of
its coda with the truth, against $N$, for the three methods of
`msnoise.core.signal.stack` (used by the `stack` and `refstack` steps).
"""

# %%
from msnoise.demo import defaults

pst = defaults("stack")
print({k: pst[k] for k in ("stack_method", "pws_timegate", "pws_power", "tfpws_nscales")})
taxis_b = synth.lag_axis(120.0, FS)
gf = synth.greens_function(taxis_b, distance=20, velocity=2.0, decay=20.0, seed=3)
coda = (np.abs(taxis_b) > 10) & (np.abs(taxis_b) < 50)
quiet = np.abs(taxis_b) > 90                     # no signal: noise only
rng_b = np.random.default_rng(0)
traces = np.array([synth.add_noise(gf, taxis_b, 0.5, window=(10, 50), seed=rng_b)
                   for _ in range(200)])


def quality(s):
    return s[coda].std() / s[quiet].std(), np.corrcoef(s[coda], gf[coda])[0, 1]


def do_stack(d, method):
    return stack(d, stack_method=method, pws_timegate=pst.pws_timegate,
                 pws_power=pst.pws_power, goal_sampling_rate=FS, freqmin=0.1,
                 freqmax=1.0, tfpws_nscales=int(pst.tfpws_nscales))


Nb = [1, 2, 5, 10, 20, 50, 100, 200]
res = {m: np.array([quality(do_stack(traces[:n], m)) for n in Nb])
       for m in ("linear", "pws", "tfpws")}
fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
for m, q in res.items():
    ax[0].loglog(Nb, q[:, 0], "o-", label=m)
    ax[1].semilogx(Nb, q[:, 1], "o-", label=m)
ax[0].loglog(Nb, res["linear"][0, 0] * np.sqrt(Nb), "k--", lw=1, label="√N")
ax[0].set(xlabel="N", ylabel="SNR of the stack")
ax[1].set(xlabel="N", ylabel="correlation with the truth (coda)")
ax[0].legend(fontsize=8)
fig.tight_layout()
plt.show()
for m, q in res.items():
    print(f"{m:7s} N=200: SNR {q[-1, 0]:7.1f}, correlation with truth {q[-1, 1]:.3f}")

# %% [markdown]
r"""
- The linear stack follows $\sqrt{N}$ and converges to the truth.
- PWS gives a much higher SNR (the noise-only lags are suppressed), but the
  waveform is weighted by the coherence: weak, late coda, where the
  coherence is low, is damped. For dv/v the waveform shape matters: compare
  the correlations.

**A transient in one trace**: an "earthquake" left in one of 20 CCFs
(amplitude 50× the noise).
"""

# %%
d = traces[:20].copy()
d[7] += 50 * synth.band_noise(taxis_b.size, FS, (0.1, 1.0), seed=9) * \
    np.exp(-((taxis_b - 30) / 5) ** 2)
for m in ("linear", "pws", "tfpws"):
    print(f"{m:7s}: correlation with truth {quality(do_stack(d, m))[1]:.3f} "
          f"(without the transient {quality(do_stack(traces[:20], m))[1]:.3f})")

# %% [markdown]
r"""
One strong transient spoils every stack: the phase-weighted stacks a little
less, as the transient is incoherent with the other traces, but none is
immune. Transients must be removed before stacking, by the temporal
normalisation of the CC step (`cc.time_norm_before_whiten`).
"""

# %% [markdown]
r"""
## 2 · Real records: how fast does a CCF converge?

CI.JRC2 and CI.TOW2 (20 km apart), 0.5–2 Hz, 2019-06-20 to 07-03 (before
the M6.4): 14 days of 30-minute windows, kept by MSNoise (`cc.keep_all = Y`).
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** `fetch_ridgecrest` takes these days from the documentation data (`msnoise.demo.data.fetch_doc_data`: a release of `ROBelgium/msnoise-testdata`, sha256-checked, copied from SCEDC), not from the data centre: the pages build quickly, always from the same records. Other days, stations or channels come from SCEDC (`source="fdsn"` always does).

**With your own data.** Point MSNoise at your archive (`msnoise datasource set local --uri /path/to/SDS --structure SDS`) or at a data centre (`--uri fdsn://https://…`, FDSN or EIDA), then download the waveforms in bulk (`msnoise utils download`) or let the steps stream them: [Getting started](../getting_started.html), [Bulk waveform download](../workflow_000/002c_fdsn_download.html).

</div>
"""

# %%
from obspy import UTCDateTime
from msnoise.demo.data import RIDGECREST, fetch_ridgecrest

from msnoise.project import MSNoiseProject

work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
STATIONS = RIDGECREST
START, END = "2019-06-20", "2019-07-03"
sds = fetch_ridgecrest(START, END)   # documentation data (SCEDC records), cached

p = MSNoiseProject.create(os.path.join(work, "tutorial2"), sds, stations=STATIONS, overwrite=True,
                   startdate=START, enddate=END,
                   config={"preprocess.preprocess_components": "Z",
                           "preprocess.remove_response": "N",
                           "cc.components_to_compute": "ZZ",
                           "cc.components_to_compute_single_station": "",
                           "cc.keep_all": "Y",
                           "filter.freqmin": 0.5, "filter.freqmax": 2.0,
                           "filter.AC": "N"})
log = p.run_workflow("--until", "cc")
print(next(line for line in log.splitlines() if "Run complete" in line))

from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p.project_dir)
r = MSNoiseResult.from_ids(connect(), preprocess=1, cc=1, filter=1)
raw = r.get_ccf_raw(pair="CI.JRC2.--:CI.TOW2.--", components="ZZ", kind="all")
das = [raw[k] for k in sorted(raw)]
X = np.vstack([d.values for d in das]).astype(float)
X = X[np.isfinite(X).all(1) & (np.abs(X).sum(1) > 0)]
lag = das[0].taxis.values
print(X.shape[0], "windows of 30 min")

# %% [markdown]
r"""
The converged CCF is not known on real data. Split the windows at random
into two halves: the stack of one half (up to 300 windows) is compared with
the stack of the *other* half, so a window is never compared with itself.
With two noisy halves, $r(N) = r_N\, r_{ref}$; the fit of the √N law gives
the SNR of one window.
"""

# %%
from scipy.optimize import curve_fit

idx = rng.permutation(len(X))
A, B = X[idx[: len(X) // 2]], X[idx[len(X) // 2:]]
win = np.abs(lag) <= 60
refB = {"linear": B.mean(0)}
Nr = np.unique(np.logspace(0, np.log10(len(A)), 18).astype(int))
methods = {"linear": lambda Y: Y.mean(0),
           "pws": lambda Y: stack(Y, "pws", pws_timegate=10.0, pws_power=2, goal_sampling_rate=FS),
           "tfpws": lambda Y: stack(Y, "tfpws", goal_sampling_rate=FS, freqmin=0.5, freqmax=2.0)}
curves = {m: [] for m in methods}
for n in Nr:
    for m, fn in methods.items():
        vals = []
        for rep in range(5 if n < 50 else 2):
            sub = A[rng.choice(len(A), n, replace=False)]
            s = fn(sub) if n > 1 or m == "linear" else sub[0]
            vals.append(np.corrcoef(s[win], refB["linear"][win])[0, 1])
        curves[m].append(np.mean(vals))

def law(N, s1, rref):
    """Expected correlation of an N-window stack (SNR s1 per window), saturating at rref."""
    return rref / np.sqrt(1 + 1 / (N * s1 ** 2))
(s1, rref), _ = curve_fit(law, Nr, curves["linear"], p0=(0.1, 0.9), bounds=([1e-3, 0.1], [10, 1]))
fig, ax = plt.subplots(figsize=(7, 4))
for m, c in zip(methods, ("tab:blue", "tab:orange", "tab:green")):
    ax.semilogx(Nr, curves[m], "o-", ms=3, color=c, label=m)
nn = np.logspace(0, np.log10(len(A)), 100)
ax.semilogx(nn, law(nn, s1, rref), "k--", lw=1, label=f"√N law: SNR of one window {s1:.2f}")
for h, lab in ((2, "1 h"), (48, "1 day"), (240, "5 days")):
    ax.axvline(h, color="0.7", lw=0.8)
    ax.text(h, 0.02, lab, fontsize=8, rotation=90)
ax.set(xlabel="N windows of 30 min", ylabel="corr with the other half", ylim=(0, 1))
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
print(f"one 30-min window: SNR {s1:.2f}; r = 0.9 × r_ref after {4 / s1 ** 2:.0f} windows "
      f"({4 / s1 ** 2 / 48:.1f} days)")

# %% [markdown]
r"""
## Reading the result

- The real CCF follows the √N law: the SNR of one 30-minute window, fitted
  on the whole curve, sets how many days a dv/v measurement needs.
- Phase-weighted stacks correlate better with the reference for few
  windows, but they change the waveform, and the gain fades as $N$ grows.
  MSNoise uses the linear stack by default, for the moving stacks and for the
  reference; ``pws`` / ``tfpws`` help when only a few windows are available
  (short moving stacks) and transients survive the preprocessing.
- The window SNR depends on the band, the station pair and the season:
  measure it on your data before choosing the moving-stack length.

Next: [Tutorial 3](nb_tutorial_cc_pcc.ipynb), CC against PCC.
"""
