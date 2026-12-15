"""Test annual-shift sensitivity with artificial filtered sources at nearby positions."""

from motion import *

from parallax import factors

result = {}
for band in (1, 2):
    groups = load(band, True)
    t, n, w, ims = map(np.array, zip(*groups))
    yr = (t - 57170) / 365.25
    centers = anchor + yr[:, None] * pm
    f = factors(t)
    # Project constant position and linear motion out of the parallax vector.
    x = np.c_[np.ones(len(t)), yr]
    g = f - x @ np.linalg.solve(x.T @ (w[:, None] * x), x.T @ (w[:, None] * f))
    amp = json.load(open("motion.json"))[str(band)]["primary"]["moving"]["peak"]
    bywidth = {}
    for width in (3.0, 3.8, 4.5):
        response = amp * np.exp(-0.5 / width**2) / width**2

        def derivative(u):
            return np.array(
                [
                    np.stack(
                        [
                            at(im, offset + axis) - at(im, offset - axis)
                            for axis in np.eye(2)
                        ],
                        axis=1,
                    )
                    / 2
                    for im, offset in zip(ims, u)
                ]
            )

        field = derivative(centers[:, None, :] + shifts[None, :, :])
        denom = (w[:, None] * g**2).sum() * response

        def score(values):
            return (values * (w[:, None] * g)[:, None, :]).sum(axis=(0, 2)) / denom

        test = []
        for p in (0.015, 0.125):
            disp = p * f
            grad = np.stack(
                [
                    amp
                    * (
                        np.exp(-np.sum((disp - axis) ** 2, axis=1) / (2 * width**2))
                        - np.exp(-np.sum((disp + axis) ** 2, axis=1) / (2 * width**2))
                    )
                    / 2
                    for axis in np.eye(2)
                ],
                axis=1,
            )
            trial = score(field + grad[:, None, :])
            ok = trial[np.isfinite(trial)]
            test.append(
                dict(
                    injected_mas=p * 1000,
                    n=len(ok),
                    recovered_mas=np.percentile(ok * 1000, [16, 50, 84]).tolist(),
                    closer_to_input=int(
                        np.sum((ok < 0.07) if p < 0.07 else (ok >= 0.07))
                    ),
                )
            )
        bywidth[width] = test
    result[band] = bywidth
    print(band, bywidth[3.8])
Path("sensitivity.json").write_text(json.dumps(result, indent=2) + "\n")
