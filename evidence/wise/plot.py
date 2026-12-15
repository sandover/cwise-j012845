"""Show early and late infrared light in a common sky frame."""

import numpy as np
import matplotlib.pyplot as plt
import json
from matplotlib.patches import Circle

data = np.load("difference.npz")
m = json.load(open("motion.json"))
fig, axes = plt.subplots(2, 3, figsize=(10.4, 7.4))
fig.subplots_adjust(
    top=0.81, bottom=0.125, left=0.135, right=0.97, hspace=0.13, wspace=0.09
)
ink = "#102e45"
fig.text(
    0.045,
    0.933,
    "WISE follows the optical track",
    size=20,
    color=ink,
    weight="bold",
)
fig.text(
    0.045,
    0.883,
    "Rings mark predictions from optical images. Each panel covers the same 36 arcseconds. East points right.",
    size=11,
    color=ink,
)
for i, band in enumerate(["2", "1"]):
    images = data[band + "all"]
    pos = m[band]["all"]["positions"]
    for j, ax in enumerate(axes[i]):
        a = images[j][42:79, 42:79]
        vmax = ([15, 15, 10] if band == "2" else [5, 5, 4])[j]
        ax.imshow(
            a,
            cmap="RdBu_r" if j == 2 else "gray",
            origin="lower",
            extent=(-18.5, 18.5, -18.5, 18.5),
            vmin=-vmax if j == 2 else -vmax * 0.3,
            vmax=vmax,
        )
        if j < 2:
            ax.add_patch(Circle(pos[j], 4.5, fill=False, color="#6fead8", lw=1.3))
        else:
            for n, (x, y) in enumerate(pos):
                ax.plot(
                    [x - (-1) ** n * 4, x - (-1) ** n * 7], [y, y], lw=1.25, color=ink
                )
                ax.text(
                    x - (-1) ** n * 11,
                    y,
                    ["Earlier", "Later"][n],
                    ha="center",
                    va="center",
                    fontsize=9,
                    color=ink,
                    bbox=dict(
                        boxstyle="round,pad=.2", fc="white", ec="none", alpha=0.88
                    ),
                )
        ax.set_xticks([])
        ax.set_yticks([])
        if not i:
            ax.set_title(
                ["2010–2016", "2020–2024", "Later minus earlier"][j],
                size=12,
                weight="bold",
                color=ink,
                pad=10,
            )
        if not j:
            ax.text(
                -0.08,
                0.5,
                ["W2\n4.6 µm", "W1\n3.4 µm"][i],
                ha="right",
                va="center",
                transform=ax.transAxes,
                color=ink,
                weight="bold",
            )
fig.text(
    0.045,
    0.062,
    "Blue shows fading light and red shows brightening. Each row uses its own contrast scale. W2 gives the clearer result.",
    fontsize=10,
    color=ink,
)
fig.savefig("movement.png", dpi=115)
