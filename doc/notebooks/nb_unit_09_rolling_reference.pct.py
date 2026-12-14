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
# Benchmark 09: rolling references, what they measure

With a **fixed** reference (``refstack.ref_begin``/``ref_end`` are dates), each
moving stack is compared with the same waveform: the result is dv/v(t), up to a
constant.

With a **rolling** reference (``ref_begin``/``ref_end`` negative, e.g. ``-10``,
``-6``), each moving stack is compared with the mean of some *previous* moving
stacks. The measurement is a **change relative to the recent past**, not
dv/v(t). This notebook shows

1. what that relative measurement looks like for a trend, a drop between two
   flat epochs, and a step followed by an exponential recovery;
2. why a cumulative sum only works when the reference is the previous window;
3. the reconstruction done by the ``*_dvv`` steps (``dvv_reconstruct=Y``):
   least-squares inversion of the known reference operator;
4. what noise does, and the anchor and smoothing options;
5. ``dvv_reconstruct=deconvolve``: removing the moving-stack smoothing too;
6. the same at waveform level: moving stacks of stretched waveforms, rolling
   reference, stretching, reconstruction.

Everything is synthetic and uses the functions of
`dvv_reconstruct` and the MSNoise rolling reference; no
project is needed. The equations are in the documentation of the dv/v aggregation step ("Rolling references").
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok

from msnoise.core.dvv_reconstruct import (
    moving_stack_operator, n_rows_without_ref, reconstruct, recursive,
    rolling_ref_operator)
from msnoise.core.workflow import compute_rolling_ref

N = 150
day = np.arange(N)
T = np.datetime64("2024-01-01", "ns") + day * np.timedelta64(1, "D")

truth = {
    "trend (0.004 %/day)": 0.004 * day,
    "drop of 0.3 % between flat epochs": np.where(day >= 75, -0.3, 0.0),
    "step + exponential recovery (15 days)":
        np.where(day >= 75, -0.3 * np.exp(-(day - 75) / 15.0), 0.0),
}


def demean(x, ref=None):
    """Remove the mean (dv/v is only known up to a constant)."""
    return x - np.nanmean(x if ref is None else ref)


# %% [markdown]
r"""
## 1 · The forward model

Moving stack ``('5D', '1D')`` (label = end of the 5-day window): the stack
dv/v is the 5-day mean of the daily dv/v, $x = K_R\,\varepsilon$.
This is what a fixed reference measures (blue).

Rolling reference ``ref_begin=-10, ref_end=-6``: the reference of row *i* is
the mean of rows *i-10 … i-6* (the 5 stacks that do not share days with the
current one). Each measurement is
$m_i = x_i - \mathrm{mean}(x_{i-10..i-6})$ (orange).
"""

# %%
R, b, e = 5, -10, -6
K_R = moving_stack_operator(T, T, f"{R}D")
H, has_ref = rolling_ref_operator(N, b, e)
lead = n_rows_without_ref(e)            # first rows have no reference

fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
for ax, (name, eps) in zip(axes, truth.items()):
    x = K_R @ eps
    m = (H @ x)[lead:]
    ax.plot(T, demean(eps), color=tok("ink"), lw=1, label="true daily dv/v")
    ax.plot(T, demean(x), "C0", lw=2, label="fixed reference (5D stacks)")
    ax.plot(T[lead:], m, "C1", lw=2, label="rolling reference: measured")
    ax.plot(T[lead:], demean(np.cumsum(m)), "C3--", label="cumsum of measured")
    ax.set_title(name, loc="left")
    ax.set_ylabel("dv/v (%)")
axes[0].legend(ncol=2)
fig.tight_layout()

# %% [markdown]
r"""
- **Trend** → a constant (the slope times the delay between the current stack
  and the centre of the reference).
- **Drop** → a pulse lasting as long as the reference window, then zero: the
  new level is forgotten.
- **Step + recovery** → a pulse, and a strongly damped tail.
- The **cumulative sum** is only right when the reference is the previous
  window (``ref_begin = ref_end = -1``); here it multiplies slow changes by the
  delay (≈ 8 rows) and distorts the rest.

## 2 · Exact inversion

$m = (I - K_{ref})\,x$, and $I - K_{ref}$ is lower triangular
with a unit diagonal: each value is the measurement plus the mean of the
values it was compared with,

$$x_i = m_i + \frac{1}{|W_i|}\sum_{k\in W_i} x_k,$$

which `recursive` computes (for
``-1, -1`` it is the cumulative sum). On a complete noise-free series it is
exact:
"""

# %%
fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
for ax, (name, eps) in zip(axes, truth.items()):
    x = K_R @ eps
    m = (H @ x)[lead:]
    rec, _ = reconstruct(T[lead:], m, np.full(m.size, 1e-3), b, e)
    ax.plot(T, demean(x), "C0", lw=4, alpha=.5, label="fixed reference")
    ax.plot(T[lead:], demean(recursive(m, b, e)), "C2", label="recursion")
    ax.plot(T[lead:], demean(rec), "k:", lw=2, label="least squares (MSNoise)")
    ax.set_title(name, loc="left")
    ax.set_ylabel("dv/v (%)")
axes[0].legend()
fig.tight_layout()

# %% [markdown]
r"""
## 3 · Noise, missing values, smoothing

The recursion integrates every measurement error (a random walk) and stops at
the first missing value. The ``*_dvv`` steps solve instead

$$\hat x = \arg\min_x \|W^{1/2}(Hx - m)\|^2 + \lambda\,\bar w\,\|D_2 x\|^2
\quad\text{with}\quad \textstyle\sum_{\text{anchor}} x = 0$$

(weights $1/\sigma^2$, $\lambda$ =
``dvv_reconstruct_smooth``, anchor = ``dvv_reconstruct_anchor``). Rows
rejected by the quality threshold are unknowns without a measurement.

The reconstruction is well posed except for the constant and the slowest
changes, so the default $\lambda = 0.01$ hardly smooths: the result has the
time resolution of a fixed-reference measurement. Not its noise: each value
sums the measurement errors back to the anchor, so the error grows with the
distance to it (2–4 times the measurement noise over 400 rows with
`-5/-1`, see the error band below). Larger values of $\lambda$ smooth over
more rows.
"""

# %%
rng = np.random.default_rng(0)
eps = truth["step + exponential recovery (15 days)"]
x = K_R @ eps
m = (H @ x)[lead:]
sigma = 0.02
mn = m + sigma * rng.standard_normal(m.size)
mn[30:34] = np.nan                                  # rejected rows

fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(T, demean(x), "C0", lw=3, alpha=.6, label="fixed reference")
ax.plot(T[lead:], mn, "C1.", ms=3, label=f"measured, σ = {sigma} %")
for lam, c in [(0.01, tok("ink")), (3, "C3"), (100, "C2")]:
    rec, err = reconstruct(T[lead:], mn, np.full(m.size, sigma), b, e, smooth=lam)
    ax.plot(T[lead:], demean(rec), c, label=f"reconstruction, λ = {lam}")
    if lam == 0.01:
        ax.fill_between(T[lead:], demean(rec) - err, demean(rec) + err,
                        color=tok("ink"), alpha=.15, lw=0, label="±1 error (λ = 0.01)")
ax.set_ylabel("dv/v (%)")
ax.legend(fontsize=8, ncol=2)
fig.tight_layout()

# %% [markdown]
r"""
The error band grows away from the anchor: the slow part of the series is
only constrained through differences, so its error grows like a random walk.
A reference further back in time (``-10..-6`` rather than ``-5..-1``) compares
stacks further apart, and the errors grow more slowly:
"""

# %%
res = {}
for (bb, ee) in [(-1, -1), (-5, -1), (-10, -6), (-20, -11)]:
    Hb, _ = rolling_ref_operator(N, bb, ee)
    lb = n_rows_without_ref(ee)
    mb = (Hb @ x)[lb:] + sigma * rng.standard_normal(N - lb)
    _, err = reconstruct(T[lb:], mb, np.full(N - lb, sigma), bb, ee)
    res[f"ref {bb}..{ee}"] = (T[lb:], err)
fig, ax = plt.subplots(figsize=(10, 3))
for k, (t, err) in res.items():
    ax.plot(t, err, label=k)
ax.set_ylabel("error (%)")
ax.set_title(f"error of the reconstruction, measurement error {sigma} %", loc="left")
ax.legend()
fig.tight_layout()

# %% [markdown]
r"""
## 4 · Removing the moving stack (``deconvolve``)

The reconstruction gives what a fixed reference would give: the dv/v of the
moving stacks, smoothed over ``R`` days and labelled at the end of the window.
``dvv_reconstruct=deconvolve`` also inverts the moving stack, solving for the
dv/v of each step window. A boxcar has spectral zeros (periods ``R/k``), so
this only works with the regularisation, and sharp changes stay rounded:
"""

# %%
eps = truth["drop of 0.3 % between flat epochs"]
x = K_R @ eps
m = (H @ x)[lead:]
fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(T, demean(eps), color=tok("ink"), lw=1, label="true daily dv/v")
ax.plot(T, demean(x), "C0", lw=2, label="fixed reference (5D stacks)")
for lam, c in [(0.01, "C3"), (0.001, "C2")]:
    full, _ = reconstruct(T[lead:], m, np.full(m.size, 1e-3), b, e, smooth=lam,
                          mov_stack=("5D", "1D"), deconvolve=True)
    ax.plot(T[lead:], demean(full), c, label=f"deconvolve, λ = {lam}")
ax.set_xlim(T[55], T[100])
ax.set_ylabel("dv/v (%)")
ax.legend()
fig.tight_layout()

# %% [markdown]
r"""
## 5 · Waveform level

The linear model assumes that the stretch of a mean waveform is the mean of
the stretches. Check it end to end: daily waveforms stretched by the true
dv/v, ``('5D','1D')`` moving stacks, MSNoise's
`compute_rolling_ref`, stretching against each
rolling reference, then reconstruction.
"""

# %%
from scipy.signal import butter, sosfiltfilt
from msnoise.s10_stretching import stretch_mat_creation

fs, n = 10.0, 801
t = (np.arange(n) - n // 2) / fs
ref = sosfiltfilt(butter(4, [0.2, 1.0], "bandpass", fs=fs, output="sos"),
                  rng.standard_normal(n)) * np.exp(-np.abs(t) / 20)
lag = (np.abs(t) > 5) & (np.abs(t) < 35)

eps = truth["step + exponential recovery (15 days)"]
daily = np.array([np.interp(t * (1 + v / 100), t, ref) for v in eps])
stacks = K_R @ daily
refs = compute_rolling_ref(stacks, b, e)
meas = np.full(N, np.nan)
for i in range(N):
    if not np.isfinite(refs[i]).all():
        continue
    mat, deltas = stretch_mat_creation(refs[i], 0.01, 400)
    c = stacks[i, lag] - stacks[i, lag].mean()
    mm = mat[:, lag] - mat[:, lag].mean(1, keepdims=True)
    cc = mm @ c / np.linalg.norm(mm, axis=1) / np.linalg.norm(c)
    meas[i] = (deltas[np.argmax(cc)] - 1) * 100
rec, _ = reconstruct(T[lead:], meas[lead:], np.full(N - lead, 0.005), b, e)

fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(T, demean(K_R @ eps), "C0", lw=3, alpha=.6, label="fixed reference (model)")
ax.plot(T, meas, "C1", label="stretching vs rolling reference")
ax.plot(T[lead:], demean(rec), "k:", lw=2, label="reconstructed")
ax.set_ylabel("dv/v (%)")
ax.legend()
fig.tight_layout()
print("RMS (reconstructed - fixed reference): %.4f %%"
      % np.sqrt(np.mean((demean(rec) - demean((K_R @ eps)[lead:])) ** 2)))

# %% [markdown]
r"""
## In a project

```sh
msnoise config set refstack.1.ref_begin -10
msnoise config set refstack.1.ref_end -6
msnoise config set stretching_dvv.1.dvv_reconstruct Y          # default
msnoise config set stretching_dvv.1.dvv_reconstruct_anchor 2024-01-01,2024-02-01
```

The network files hold the reconstructed series (attribute
``dvv_reference``); the per-pair files also keep the measurements against the
rolling reference (``dvv_relative``, ``err_relative``).
"""
