"""Plant known parallaxes into translated native sky patches."""

from pixels import z, y, extra, np, json, Path, all_frames, out, solve, refraction_basis
from native import fits, WCS, ORIGIN, SCALE, stamp
import os

stress = os.environ.get("STRESS") == "1"
n = 100
jitter_rng = np.random.default_rng(776032)
rng = np.random.default_rng(470209)
beta = np.array(out["all baseline"]["fit"])
for f in all_frames:
    path = next(
        root / f.row["path"]
        for root in [z, y, extra]
        if (root / f.row["path"]).exists()
    )
    with fits.open(path) as hd:
        h = next(h for h in hd if h.data is not None and h.data.ndim == 2)
        w = WCS(h.header).celestial
        xy = w.all_world2pix(
            np.atleast_2d(ORIGIN + f.raw_origin / SCALE), 0, quiet=True
        )[0]
        patches = []
        for dx, dy in rng.permutation(
            [
                (i, j)
                for i in range(-120, 121, 20)
                for j in range(-120, 121, 20)
                if i * i + j * j >= 800
            ]
        ):
            box = stamp(h.data, xy + [dx, dy], 9)
            if box is None:
                continue
            values = box[2].ravel()
            data = (values - f.q @ (f.q.T @ values)) / f.noise
            if np.max(abs(data)) < 8:
                patches.append(data)
        assert len(patches) > 20
        f.background = np.array(patches)[
            rng.choice(len(patches), n, replace=len(patches) < n)
        ]
        f.npatch = len(patches)
    t = f.row["mjd"]
    pos = beta[:2] + beta[2:4] * (t - 57170) / 365.25
    isY = f.row["band"] == "Y"
    pos += beta[4:6] * isY + refraction_basis([t])[0] * beta[6 + int(isY)]

    def template(plx, jitter=0, width=1):
        offset = f.inverse @ (
            pos
            + jitter
            + np.array(f.row["epoch_factor"]) * plx
            + f.registration
            - f.raw_origin
        )
        v = np.exp(-0.5 * np.sum(((f.u - offset) * f.inv_width / width) ** 2, axis=1))
        return (v - f.q @ (f.q.T @ v)) / width**2

    v = template(beta[-1])
    amp = max(0, v @ f.centered) / (v @ v) / f.noise
    perturb = (
        [
            (
                jitter_rng.normal(size=2) * np.hypot(20, f.row["reference"]["error"]),
                jitter_rng.uniform(0.85, 1.15),
            )
            for i in range(n)
        ]
        if stress
        else [(0, 1)] * n
    )
    f.signal = {k: [template(k, j, w) * amp for j, w in perturb] for k in (15, 125)}
scores = {}
for k in [15, 125]:
    results = []
    for i in range(n):
        for f in all_frames:
            f.centered = (f.background[i] + f.signal[k][i]) * f.noise
        results.append(solve(all_frames, trial=True))
    scores[str(k)] = results
    print(
        k, sum(s > 0 for s in results), np.percentile(results, [5, 50, 95]), flush=True
    )
Path("stress.json" if stress else "injection.json").write_text(
    json.dumps(dict(scores=scores, patches=[f.npatch for f in all_frames]), indent=2)
    + "\n"
)
