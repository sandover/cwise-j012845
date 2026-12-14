"""Display measured SPHEREx flux and the withheld season comparisons."""

import numpy as np
import matplotlib.pyplot as plt
import json

s = np.genfromtxt("shape.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
d = json.load(open("challenge.json"))
fig = plt.figure(figsize=(11, 7.3), facecolor="white")
ink = "#112F46"
teal = "#087969"
gold = "#BE6324"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "font.size": 11,
    }
)
fig.text(
    0.08,
    0.925,
    "CWISE J012845.26−450548.0 favors a mid-T spectrum",
    weight="bold",
    size=20,
)
fig.text(
    0.08,
    0.873,
    "123 SPHEREx measurements in three seasons  /  Each comparison spectrum has one brightness adjustment.",
    size=11,
)
ax = fig.add_axes([0.095, 0.40, 0.86, 0.403])
for j, (lo, hi) in enumerate([(0.95, 1.35), (1.45, 1.80), (1.95, 2.35)]):
    use = (s["um"] >= lo) & (s["um"] <= hi)
    for col, label, color, lw in [
        ("L", "Best L standard", gold, 1.8),
        ("T", "Best T standard (T4)", teal, 2.5),
    ]:
        ax.plot(
            s["um"][use],
            s[col][use],
            color=color,
            lw=lw,
            label=label if not j else None,
        )
    for k, x in enumerate(np.arange(lo, hi, 0.055)):
        mask = use & (s["um"] >= x) & (s["um"] < x + 0.055)
        if not mask.any():
            continue
        w = s["error"][mask] ** -2
        ax.errorbar(
            np.average(s["um"][mask], weights=w),
            np.average(s["uJy"][mask], weights=w),
            1 / np.sqrt(w.sum()),
            fmt="o",
            ms=5,
            capsize=2,
            color=ink,
            mec="white",
            mew=0.6,
            label="Target, grouped by wavelength" if not j and not k else None,
        )
for a, b in [(1.35, 1.45), (1.8, 1.95)]:
    ax.axvspan(a, b, color="#ebeff2", zorder=-1)
ax.legend(loc="upper right", fontsize=9, frameon=False, ncol=3)
ax.set(xlim=(0.93, 2.37), xlabel="Wavelength (microns)", ylabel="Flux density (µJy)")
ax.set_ylim(top=ax.get_ylim()[1] * 1.2)
ax.spines[["top", "right"]].set_visible(False)
ax.axhline(0, color="#acb9c5", lw=0.75)
fig.text(
    0.08,
    0.267,
    "Which standard best predicts a season we left out?",
    weight="bold",
    size=13,
)
for j, (r, t) in enumerate(
    zip(d["seasons"], ["June 2025", "Late 2025", "June–July 2026"])
):
    x = 0.08 + 0.3 * j
    fig.text(x, 0.208, t, size=11, weight="bold")
    for k, (g, color) in enumerate([("T", teal), ("L", gold), ("M", ink)]):
        fig.text(
            x + 0.087 * k,
            0.162,
            f"{g}  {r['predict'][g]:.1f}",
            color=color,
            size=11,
            weight="bold" if not k else "normal",
        )
fig.text(
    0.08,
    0.087,
    "Lower prediction error wins within each season. We fit the other two seasons and kept each scale fixed.",
    size=10,
)
fig.text(
    0.08,
    0.048,
    "Gray bands mark gaps we excluded because Earth’s atmosphere complicates ground-based reference spectra.",
    size=10,
)
fig.savefig("spectrum.png", dpi=135)
