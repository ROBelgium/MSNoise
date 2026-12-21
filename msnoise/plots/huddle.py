"""Plots of :func:`msnoise.core.huddle.huddle` results."""
import numpy as np


def plot_selfnoise(ds, show=True, outfile=None, quantile=0.5, mean=True):
    """PSD and self-noise per sensor, one panel per component, against period.

    NLNM/NHNM (Peterson 1993) are drawn when the units are acceleration.
    """
    import matplotlib.pyplot as plt
    comps = list(ds.component.values)
    fig, axes = plt.subplots(1, len(comps), figsize=(4.2 * len(comps), 4.2),
                             sharey=True, squeeze=False)
    f = ds.frequency.values
    with np.errstate(divide="ignore"):
        per = 1.0 / f
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    acc = ds.attrs.get("units", "").startswith("(m/s^2)")
    for ax, c in zip(axes[0], comps):
        for k, s in enumerate(ds.sensor.values):
            col = colors[k % len(colors)]
            r = ds.sel(sensor=s, component=c)
            ax.semilogx(per, r.psd_db.sel(quantile=quantile, method="nearest"), color=col,
                        lw=0.6, alpha=0.5)
            y = r.selfnoise_mean_db if mean else r.selfnoise_db.sel(quantile=quantile,
                                                                    method="nearest")
            ax.semilogx(per, y, color=col, lw=1.6, label=str(s))
        if acc:
            from obspy.signal.spectral_estimation import get_nhnm, get_nlnm
            for fn in (get_nlnm, get_nhnm):
                p, db = fn()
                ax.semilogx(p, db, color="0.5", lw=1, ls="--")
        fin = per[np.isfinite(per)]
        ax.set_xlim(fin.min(), fin.max())
        ax.set_title(f"{c}  (thin: PSD, thick: self-noise)", fontsize=9)
        ax.set_xlabel("period (s)")
        ax.grid(alpha=0.3, which="both")
    axes[0][0].set_ylabel("dB re 1 (m/s²)²/Hz" if acc else "dB re 1 count²/Hz")
    axes[0][-1].legend(fontsize=7, loc="best")
    fig.tight_layout()
    if outfile:
        fig.savefig(outfile, dpi=150)
    if show:
        plt.show()
    return fig


def plot_relative(ds, component="Z", show=True, outfile=None, coh_min=0.9):
    """Relative response (amplitude, phase) and coherence against the reference."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
    f = ds.frequency.values
    for s in ds.sensor.values:
        r = ds.sel(sensor=s, component=component)
        good = r.coherence.values >= coh_min
        for ax, y in zip(axes, (r.rel_amp.values, r.rel_phase.values, r.coherence.values)):
            yy = np.where(good, y, np.nan) if ax is not axes[2] else y
            ax.semilogx(f, yy, lw=1, label=str(s))
    axes[0].set_ylabel("|H / H_{ref}|")
    axes[1].set_ylabel("phase (deg)")
    axes[2].set_ylabel("coherence")
    axes[2].set_xlabel("frequency (Hz)")
    axes[0].set_title(f"{component}, reference {ds.rel_reference.sel(component=component).item()}",
                      fontsize=9)
    axes[0].legend(fontsize=7)
    for ax in axes:
        ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    if outfile:
        fig.savefig(outfile, dpi=150)
    if show:
        plt.show()
    return fig
