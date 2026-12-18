"""Draw the motion and parallax figures from the released tables."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.time import Time

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "output", type=Path, help="Directory for motion.png and parallax.png"
)
out = parser.parse_args().output
out.mkdir(parents=True, exist_ok=True)
ink, teal, gold, blue = "#182d43", "#00756f", "#ae510c", "#4758a4"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)


def table(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def canvas(title, subtitle):
    fig = plt.figure(figsize=(10, 4.4))
    fig.text(0.04, 0.90, title, weight="bold", fontsize=17)
    fig.text(0.04, 0.82, subtitle, color="#415568")
    return fig


rows = table("positions.csv")
years = Time([float(r["mjd_utc"]) for r in rows], format="mjd").decimalyear
fig = canvas(
    "The source moved about 4 arcseconds east in nine years",
    "21 original positions on 20 nights. Bars show one standard error on each axis.",
)
ax = fig.add_axes([0.105, 0.19, 0.86, 0.52])
ax.set_axisbelow(True)
ax.grid(color="#e4eaf0")
for name, marker, color, mask in [
    ("VISTA J", "D", gold, [r["band"] == "J" for r in rows]),
    ("DECam camera test", "s", blue, [r["utc"].startswith("2013-09-19") for r in rows]),
    (
        "Dark Energy Survey",
        "o",
        teal,
        [r["band"] != "J" and not r["utc"].startswith("2013-09-19") for r in rows],
    ),
]:

    def col(k):
        return np.array([float(r[k]) for r in rows])[mask] / 1000

    ax.errorbar(
        col("east_mas"),
        col("north_mas"),
        xerr=col("sigma_east_mas"),
        yerr=col("sigma_north_mas"),
        fmt=marker,
        color=color,
        mec="white",
        mew=0.7,
        ms=7,
        elinewidth=1.2,
        label=name,
    )
for year, offset in [(2009, (7, 14)), (2013, (-32, 48)), (2018, (-15, -53))]:
    i = np.where(years.astype(int) == year)[0][0]
    ax.annotate(
        str(year),
        tuple(float(rows[i][k]) / 1000 for k in ("east_mas", "north_mas")),
        xytext=offset,
        textcoords="offset points",
        weight="bold",
        fontsize=10,
    )
ax.set(
    xlabel="East offset (arcsec)",
    ylabel="North offset (arcsec)",
    xlim=(-3, 1.6),
    ylim=(-0.36, 1.15),
)
ax.legend(
    loc="upper left", ncol=3, bbox_to_anchor=(0, 1.16), frameon=False, borderaxespad=0
)
fig.savefig(out / "motion.png", dpi=175)
plt.close(fig)

fits = {r["test"]: r for r in table("sensitivity.csv")}
pixels = json.loads((HERE.parent / "data/pixels.json").read_text())
fig = canvas(
    "Parallax depends on the images and how we measure them",
    "These fits share observations. Bars show formal 1σ errors. Diamonds show pixel fits without error bars.",
)
ax = fig.add_axes([0.32, 0.18, 0.51, 0.58])
ax.set_axisbelow(True)
ax.grid(axis="x", color="#e4eaf0")
labels = []
for i, (label, key) in enumerate(
    [
        ("Original positions", "original"),
        ("Local Gaia fit", "rectified"),
        ("Local fit, DES only", "DES only"),
        ("Pixels, 19 DES images", "qualified baseline"),
        ("Pixels, 30 DECam images", "all baseline"),
    ]
):
    labels.append(label)
    if key in fits:
        x, err = [float(fits[key]["gaussian_" + s]) for s in ("mas", "sigma_mas")]
        ax.errorbar(x, i, xerr=err, fmt="o", color=teal, ms=8, lw=2, capsize=4)
        value = f"{x:.1f} ± {err:.1f}"
    else:
        x = pixels[key]["mas"]
        ax.plot(x, i, "D", color=gold, ms=8)
        value = f"{x:.1f}"
    ax.text(
        1.04, i, value, transform=ax.get_yaxis_transform(), va="center", weight="bold"
    )
ax.set(
    yticks=range(5),
    yticklabels=labels,
    ylim=(4.55, -0.55),
    xlim=(0, 140),
    xlabel="Parallax (milliarcseconds)",
)
ax.axhline(2.5, color="#c9d4dd", lw=1)
fig.savefig(out / "parallax.png", dpi=175)
