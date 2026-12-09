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
# Benchmark 01: preprocessing, alignment, gaps and resampling

**Step:** `preprocess`. **Function used:**
`msnoise.core.preprocessing.apply_preprocessing_to_stream`, the function the
step applies to every station-day.

## What the step does

1. **Sub-sample alignment** (`check_and_phase_shift`): samples that do not
   fall on the grid of the CC sampling rate are moved onto it (Fourier phase
   shift), so that two stations sample the same instants.
2. **Gaps** shorter than `preprocess_max_gap` seconds are interpolated;
   longer ones split the trace.
3. Detrend, taper (`preprocess_taper_length`), high-pass
   (`preprocess_highpass`) and anti-alias low-pass (`preprocess_lowpass`).
4. **Resampling** to `cc_sampling_rate` (`resampling_method`: Decimate, an
   integer factor, or Lanczos), then alignment again.
5. (Instrument response removal, `remove_response`, not shown here.)

## The known answer

Two stations record **the same** ground motion (a sum of sines at 0.2, 0.5
and 2 Hz, plus noise) at 100 Hz; station B's first sample is 13 ms late and
B has a 4-s gap. After preprocessing, both must be on the same 20 Hz grid,
with **zero** delay between them and the in-band amplitudes unchanged.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
from obspy import Stream, Trace, UTCDateTime
from obspy.core import AttribDict

from msnoise.core.preprocessing import apply_preprocessing_to_stream
from msnoise.demo import defaults

pp = defaults("preprocess")
print({k: pp[k] for k in ("cc_sampling_rate", "resampling_method", "preprocess_lowpass",
                          "preprocess_highpass", "preprocess_max_gap",
                          "preprocess_taper_length")})

fs_raw, dur = 100.0, 3600.0
t0 = UTCDateTime("2024-01-01T00:00:00")
freqs, amps = (0.2, 0.5, 2.0), (1.0, 0.5, 0.25)
rng = np.random.default_rng(0)


def ground(t):
    return sum(a * np.sin(2 * np.pi * f * t) for f, a in zip(freqs, amps))


def record(station, offset, gap=None):
    t = np.arange(int(dur * fs_raw)) / fs_raw + offset
    x = ground(t) + 0.05 * rng.standard_normal(t.size)
    tr = Trace(x.astype(np.float64))
    tr.stats.update(dict(network="SY", station=station, location="00", channel="HHZ",
                         sampling_rate=fs_raw, starttime=t0 + offset))
    if gap is None:
        return Stream([tr])
    a, b = gap
    return Stream([tr.slice(t0, t0 + a), tr.slice(t0 + b, t0 + dur)])


st = record("A", 0.0) + record("B", 0.013, gap=(1800.0, 1804.0))
print(st)

params = AttribDict(preprocess=pp, global_=AttribDict(response_path=""))


def run(stream, **over):
    p = AttribDict(preprocess=AttribDict(dict(pp, **over)), global_=params.global_)
    return apply_preprocessing_to_stream(stream.copy(), p)


out = run(st)
print(out)

# %% [markdown]
r"""
## Same grid, zero delay
"""

# %%
a, b = out.select(station="A")[0], out.select(station="B")[0]
print(f"A starts {a.stats.starttime}, B starts {b.stats.starttime}  "
      f"(grid offset of B: {(b.stats.starttime - t0) * a.stats.sampling_rate % 1:.3f} samples)")


def delay(x, y, fs):
    """Delay of y relative to x from the cross-spectrum phase (s)."""
    n = min(x.size, y.size)
    X, Y = np.fft.rfft(x[:n]), np.fft.rfft(y[:n])
    f = np.fft.rfftfreq(n, 1 / fs)
    sel = [np.argmin(np.abs(f - fr)) for fr in freqs]
    ph = np.angle(Y[sel] * np.conj(X[sel]))
    return -ph / (2 * np.pi * np.array(freqs))


i0 = int(round((b.stats.starttime - a.stats.starttime) * a.stats.sampling_rate))
xa, xb = a.data[max(i0, 0):], b.data
d = delay(xa[:int(1700 * 20)], xb[:int(1700 * 20)], a.stats.sampling_rate)
print("delay of B vs A at", freqs, "Hz:", np.round(d * 1000, 3), "ms  (truth 0)")

# %% [markdown]
r"""
Without the alignment, B would be sampled 13 ms later than A: a 13-ms
delay at every lag of their cross-correlation, i.e. a clock error. Compare
with the raw data resampled without phase shift:
"""

# %%
naive = st.copy()
for tr in naive:
    tr.filter("lowpass", freq=8.0, corners=8, zerophase=True)
    tr.decimate(5, no_filter=True)
xa_n = naive.select(station="A")[0].data
xb_n = naive.select(station="B")[0].data
print("naive decimation, delay of B vs A:",
      np.round(delay(xa_n[:int(1700 * 20)], xb_n[:int(1700 * 20)], 20.0) * 1000, 3), "ms")

# %% [markdown]
r"""
(The naive delay is −13 ms because B's samples carry B's own, later,
start time: sample *k* of B is 13 ms later than sample *k* of A.)

## The gap and the amplitudes
"""

# %%
fig, ax = plt.subplots(2, 1, figsize=(10, 5))
tb = b.times() + (b.stats.starttime - t0)
ax[0].plot(tb, b.data, lw=.5)
ax[0].set_xlim(1790, 1815)
ax[0].axvspan(1800, 1804, color="C3", alpha=.2, label="gap (interpolated)")
ax[0].legend()
ax[0].set_xlabel("time (s)")
for tr, c in ((a, "C0"), (b, "C1")):
    sp = np.abs(np.fft.rfft(tr.data)) * 2 / tr.stats.npts
    ax[1].semilogy(np.fft.rfftfreq(tr.stats.npts, 1 / tr.stats.sampling_rate), sp,
                   c, lw=.5, label=tr.stats.station)
for f_, a_ in zip(freqs, amps):
    ax[1].plot(f_, a_, "kx", ms=8)
ax[1].set_xlim(0, 10)
ax[1].set_ylim(1e-5, 2)
ax[1].set_xlabel("frequency (Hz)")
ax[1].set_ylabel("amplitude")
ax[1].legend()
fig.tight_layout()

# %% [markdown]
r"""
The crosses are the true amplitudes: in the band they are kept (the taper
removes a little energy at the ends of the trace); above
`preprocess_lowpass` (8 Hz) everything is removed before decimating, so
nothing aliases.

## Parameter sweep: resampling method and gap length
"""

# %%
for method in ("Decimate", "Lanczos"):
    o = run(st, resampling_method=method)
    a_, b_ = o.select(station="A")[0], o.select(station="B")[0]
    j = int(round((b_.stats.starttime - a_.stats.starttime) * 20))
    dd = delay(a_.data[max(j, 0):][:34000], b_.data[:34000], 20.0)
    print(f"{method:8s}: {len(o)} trace(s), delay {np.round(dd * 1000, 3)} ms")
for max_gap in (2.0, 10.0):
    o = run(st, preprocess_max_gap=max_gap)
    print(f"preprocess_max_gap {max_gap:4.1f} s: station B in "
          f"{len(o.select(station='B'))} piece(s)")

# %% [markdown]
r"""
A gap longer than `preprocess_max_gap` splits the trace: the CC step then
skips the windows that are not complete.

## Try it

- Change the offset of B (any fraction of a sample) or its sampling rate.
- Put a sine above `preprocess_lowpass` and check it is gone.
"""
