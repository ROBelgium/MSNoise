r"""Plot: PSD of one channel
------------------------

From the PSDs of :ref:`step_psd` (dB relative to 1 (m/s²)²/Hz, the PPSD
convention of :footcite:t:`McNamara2004`):

- the 5th, 50th and 95th percentiles against the new low and high noise
  models of :footcite:t:`Peterson1993`;
- the spectrogram (time × period).

A station far above the high noise model, or a narrow peak, points to a site
or instrument problem.

.. code-block:: sh

    msnoise stats plot-psd YA.UV01.00.HHZ -o uv01.png
    msnoise stats plot-psd YA.UV01.00.HHZ --period-lim 0.1:20

Options
~~~~~~~

.. include:: /clickhelp/msnoise-stats-plot-psd.rst

.. footbibliography::
"""

from .theme import ink, tok
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.gridspec import GridSpec

from ..core.db import connect, get_logger


def load_psd(seed_id, psd_id=1):
    """Concatenate the daily PSD files of *seed_id* along ``times``.

    :returns: :class:`xarray.DataArray` ``(times, periods)`` or ``None``.
    """
    from ..results import MSNoiseResult
    db = connect()
    try:
        r = MSNoiseResult.from_ids(db, psd=psd_id)
        days = r.get_psd(seed_id=seed_id)
    finally:
        db.close()
    if not days:
        return None
    parts = [ds["PSD"].load() for _, ds in sorted(days.items())]
    units = {str(ds.attrs.get("psd_unit", "acceleration")) for ds in days.values()}
    da = xr.concat(parts, dim="times").sortby("times")
    da.attrs["psd_unit"] = units.pop() if len(units) == 1 else "mixed"
    # daily files overlap by half a window at midnight: keep the first copy
    _, idx = np.unique(da["times"].values, return_index=True)
    return da.isel(times=np.sort(idx))


def main(seed_id, psd_id=1, period_lim=None, cmap=None,
         color_lim=None, show=False, outfile=None, loglevel="INFO"):
    """Plot PSD percentiles and spectrogram for *seed_id* (NET.STA.LOC.CHAN)."""
    logger = get_logger("msnoise.plot_psd", loglevel, with_pid=True)
    da = load_psd(seed_id, psd_id)
    if da is None or da.sizes.get("times", 0) == 0:
        logger.error(f"No PSD data for {seed_id} in psd_{psd_id}: run "
                     f"'msnoise stats compute-psd' first (or check the SEED id "
                     f"NET.STA.LOC.CHAN).")
        return None

    periods = da["periods"].values
    psd = da.values
    if period_lim is None:
        period_lim = (float(periods.min()), float(periods.max()))
    fig = plt.figure(figsize=(8.2, 11.0))
    gs = GridSpec(2, 2, width_ratios=[30, 1], hspace=0.3, wspace=0.05,
                  left=0.12, right=0.88, top=0.92, bottom=0.08)

    ax1 = fig.add_subplot(gs[0, 0])
    q05, q50, q95 = np.nanpercentile(psd, [5, 50, 95], axis=0)
    ax1.fill_between(periods, q05, q95, color=tok("faint"), label="5–95 %")
    ax1.semilogx(periods, q50, color=ink(), lw=1.5, label="median")
    unit = da.attrs.get("psd_unit", "acceleration")
    if unit == "mixed":
        logger.warning(f"{seed_id}: PSDs in counts and in acceleration "
                       "(psd_response = auto): not comparable on one plot")
    try:
        if unit != "acceleration":
            raise ImportError       # noise models are in acceleration only
        from obspy.signal.spectral_estimation import get_nlnm, get_nhnm
        p, nlnm = get_nlnm()
        ax1.semilogx(p, nlnm, color=tok("muted"), ls="--", lw=1, label="NLNM / NHNM")
        p, nhnm = get_nhnm()
        ax1.semilogx(p, nhnm, color=tok("muted"), ls="--", lw=1)
    except Exception:  # pragma: no cover - obspy always present in practice  # noqa: S110
        pass
    ax1.set_xlim(*period_lim)
    ax1.set_xlabel("Period [s]")
    ax1.set_ylabel("Amplitude [dB re 1 count²/Hz]" if unit == "counts"
                   else "Amplitude [dB re 1 (m/s²)²/Hz]")
    ax1.legend(loc="lower right")

    ax2 = fig.add_subplot(gs[1, 0])
    kw = {}
    if color_lim:
        kw["vmin"], kw["vmax"] = color_lim
    im = ax2.pcolormesh(da["times"].values, periods, psd.T, cmap=cmap or tok("seq"),
                        shading="nearest", rasterized=True, **kw)
    ax2.set_yscale("log")
    ax2.set_ylim(*period_lim)
    ax2.set_ylabel("Period [s]")
    cb = fig.colorbar(im, cax=fig.add_subplot(gs[1, 1]))
    cb.set_label("Amplitude [dB]")
    plt.setp(ax2.get_xticklabels(), rotation=30, ha="right")
    fig.suptitle(f"{seed_id} — psd_{psd_id} — {da.sizes['times']} PSD windows")

    if outfile:
        logger.info(f"Saving to: {outfile}")
        fig.savefig(outfile)
    if show:
        plt.show()
    plt.close(fig)
    return outfile
