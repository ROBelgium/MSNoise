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
# Benchmark 03: stacking, linear and phase-weighted

**Steps:** `stack` (moving stacks, `stack.stack_method`) and `refstack`
(reference, `refstack.stack_method`). **Function used:**
`msnoise.core.signal.stack`, as in both steps.

## What the step does

- **linear**: $s(t) = \frac{1}{N}\sum_j d_j(t)$. Incoherent noise decreases
  as $1/\sqrt{N}$; the waveform is unchanged.
- **pws** (Schimmel & Paulssen, 1997): the linear stack is multiplied by the
  phase coherence of the traces, $c(t)^{\nu}$, with
  $c(t) = |\frac{1}{N}\sum_j e^{i\phi_j(t)}|$ smoothed over `pws_timegate`
  seconds, $\nu$ = `pws_power`. Incoherent parts are suppressed more than
  $1/\sqrt{N}$, but the amplitudes are no longer linear.
- **tfpws**: the coherence is computed per scale of a wavelet transform and
  averaged over scales (an approximation of Schimmel et al., 2011).

## The known answer

$N$ CCFs = the same Green's function + independent noise (SNR 0.5 each).
The stack should look like the Green's function: we measure the SNR of the
stack (coda window vs noise) and its correlation with the truth, as a
function of $N$.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt

from msnoise.core.signal import stack
from msnoise.demo import defaults, synth

fs = 20.0
taxis = synth.lag_axis(120.0, fs)
pst = defaults("stack")
print({k: pst[k] for k in ("stack_method", "pws_timegate", "pws_power", "tfpws_nscales")})

gf = synth.greens_function(taxis, distance=20, velocity=2.0, decay=20.0, seed=3)
coda = (np.abs(taxis) > 10) & (np.abs(taxis) < 50)
quiet = np.abs(taxis) > 90                       # no signal: noise only
rng = np.random.default_rng(0)
N_max = 200
traces = np.array([synth.add_noise(gf, taxis, 0.5, window=(10, 50), seed=rng)
                   for _ in range(N_max)])


def quality(s):
    snr = s[coda].std() / s[quiet].std()
    corr = np.corrcoef(s[coda], gf[coda])[0, 1]
    return snr, corr


def do_stack(d, method):
    return stack(d, stack_method=method, pws_timegate=pst.pws_timegate,
                 pws_power=pst.pws_power, goal_sampling_rate=fs, freqmin=0.1,
                 freqmax=1.0, tfpws_nscales=int(pst.tfpws_nscales))


# %% [markdown]
r"""
## Stacks of 10 and 200 traces
"""

# %%
fig, ax = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
for a, m in zip(ax, ("linear", "pws", "tfpws")):
    for n, c in ((10, "C1"), (200, "C0")):
        s = do_stack(traces[:n], m)
        a.plot(taxis, s / np.abs(s).max(), c, lw=.7, label=f"{m}, N={n}")
    a.plot(taxis, gf / np.abs(gf).max() - 1.5, "k", lw=.7, label="truth (offset)")
    a.legend(fontsize=7, loc="upper right")
    a.set_xlim(-80, 80)
ax[-1].set_xlabel("lag (s)")
fig.tight_layout()

# %% [markdown]
r"""
## SNR and fidelity against $N$
"""

# %%
Ns = [1, 2, 5, 10, 20, 50, 100, 200]
res = {m: np.array([quality(do_stack(traces[:n], m)) for n in Ns])
       for m in ("linear", "pws", "tfpws")}
fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
for m, r in res.items():
    ax[0].loglog(Ns, r[:, 0], "o-", label=m)
    ax[1].semilogx(Ns, r[:, 1], "o-", label=m)
ax[0].loglog(Ns, res["linear"][0, 0] * np.sqrt(Ns), "k--", lw=1, label="√N")
ax[0].set_xlabel("N")
ax[0].set_ylabel("SNR of the stack")
ax[1].set_xlabel("N")
ax[1].set_ylabel("correlation with the truth (coda)")
ax[0].legend(fontsize=8)
fig.tight_layout()
for m, r in res.items():
    print(f"{m:7s} N=200: SNR {r[-1, 0]:7.1f}, correlation with truth {r[-1, 1]:.3f}")

# %% [markdown]
r"""
- The linear stack follows $\sqrt{N}$ and converges to the truth.
- PWS gives a much higher SNR (the noise-only lags are suppressed), but the
  waveform is weighted by the coherence: amplitudes are not linear, and
  weak, late coda, where the coherence is low, is damped. For dv/v the
  waveform shape matters: compare the correlations.

## A transient in one trace

An "earthquake" left in one of 20 CCFs (amplitude 50× the noise):
"""

# %%
d = traces[:20].copy()
d[7] += 50 * synth.band_noise(taxis.size, fs, (0.1, 1.0), seed=9) * \
    np.exp(-((taxis - 30) / 5) ** 2)
for m in ("linear", "pws", "tfpws"):
    print(f"{m:7s}: correlation with truth {quality(do_stack(d, m))[1]:.3f} "
          f"(without the transient {quality(do_stack(traces[:20], m))[1]:.3f})")

# %% [markdown]
r"""
One strong transient spoils every stack: the phase-weighted stacks a little
less, as the transient is incoherent with the other traces, but none is
immune. Transients must be removed before stacking, by the temporal
normalisation of the CC step (`time_norm_before_whiten`, Benchmark 02).

## Try it

- Change `pst.pws_power` (0 = linear) and `pst.pws_timegate`.
- Make the noise coherent (a second, weaker Green's function in some
  traces) and see which stack keeps it.
"""
