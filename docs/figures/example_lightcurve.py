"""Draw docs/_static/example_lightcurve.png, the light curve on the front page.

    python docs/figures/example_lightcurve.py <_MCMC file> docs/_static/example_lightcurve.png

The file is the aperture-5 `_MCMC` table of SPECULOOS-3 (Sp2049+3336) from Artemis on 2 August 2023, made by orchard
5.1.1. It is not in the repository; `docs/data-products.md` describes its columns.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Gillon et al. 2024, Table 1: mid-transit time (BJD_TDB - 2450000), period (days), duration (days)
T0, PERIOD, DURATION = 9790.58344, 0.71912603, 27.36 / 1440
BIN = 5 / 60  # hours
INK, MUTED, GRID, POINTS, BINNED, BAND = "#333f4d", "#5b6472", "#e5e7eb", "#b6bdc8", "#1f3a5f", "#f9e2da"


def main(table, image):
    data = np.genfromtxt(table, names=True, deletechars="")
    time, flux = data["BJDTDBMID-2450000"], data["DIFF_FLUX"]
    epoch = np.round((np.median(time) - T0) / PERIOD)
    epoch = min((epoch - 1, epoch, epoch + 1), key=lambda n: 0 if time[0] < T0 + n * PERIOD < time[-1] else 1)
    hours = (time - (T0 + epoch * PERIOD)) * 24
    flux = 100 * flux / np.nanmedian(flux)

    index = np.floor(hours / BIN)
    bins = [index == i for i in np.unique(index)]
    binned = np.array([(hours[b].mean(), np.median(flux[b])) for b in bins if b.sum() >= 4])

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#9aa3af"})
    figure, axes = plt.subplots(figsize=(9, 4.1), dpi=200)
    half = DURATION * 24 / 2
    axes.axvspan(-half, half, color=BAND, lw=0, zorder=0)
    axes.plot(hours, flux, ".", ms=4, mew=0, color=POINTS, label="One 25-second exposure", zorder=2)
    axes.plot(*binned.T, "o", ms=5.5, mew=0.6, mec="white", color=BINNED, label="5-minute median", zorder=3)
    axes.set_ylim(98.1, 101.5)
    outside = int(((flux < 98.1) | (flux > 101.5)).sum())
    axes.set_xlim(hours[0] - 0.1, hours[-1] + 0.1)
    axes.grid(axis="y", color=GRID, lw=0.8)
    axes.set_axisbelow(True)
    axes.spines[["top", "right"]].set_visible(False)
    axes.set_xlabel("Hours from mid-transit")
    axes.set_ylabel("Brightness (%)")
    axes.text(half + 0.07, 101.42, "Transit of SPECULOOS-3 b", va="top", fontsize=10)
    axes.legend(loc="lower right", frameon=False, ncol=2, handletextpad=0.2, columnspacing=1.2, fontsize=10)
    figure.tight_layout()
    figure.savefig(image, facecolor="white")
    print("epoch {:.0f}, {} exposures, {} outside the axes, exposure {:g} s, median step {:.1f} s".format(
        epoch, len(hours), outside, np.median(data["EXPOSURE"]), np.median(np.diff(hours)) * 3600))


if __name__ == "__main__":
    main(*sys.argv[1:])
