"""Compare predicted infrared light and motion using common sky and fixed offsets."""

import sys, csv, json, warnings
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
from astropy.time import Time

warnings.filterwarnings("ignore", message="All-NaN slice encountered")
cache = Path(sys.argv[1])
m = json.load(open("anchor.json"))
anchor = np.array(m["fit_position_arcsec_relative_to_catwise"])
pm = np.array(m["pm_arcsec_per_year"])
rng = np.random.default_rng(777)
rows = list(csv.DictReader(open("forecast.csv")))


def stack(arr, weights):
    good = np.isfinite(arr)
    denom = np.sum(good * weights[:, None, None], axis=0)
    num = np.nansum(arr * weights[:, None, None], axis=0)
    return np.divide(
        num, denom, out=np.full_like(num, np.nan), where=denom > 0.5 * weights.sum()
    )


def load(b, quality):
    meta = []
    imgs = []
    noise = []
    for r in rows:
        if int(r["band"]) != b or quality and not int(r["good"]):
            continue
        f = cache / (r["file"] + ".weighted.npz")
        if not f.exists():
            continue
        with np.load(f) as d:
            img = d["image"]
            if np.isfinite(img[46:75, 46:75]).mean() < 0.80:
                continue
            noise.append(float(d["noise"]))
            imgs.append(img)
            meta.append(r)
    t = np.array([float(r["mjd"]) for r in meta])
    weights = 1 / np.maximum(noise, 0.6 * np.median(noise)) ** 2
    groups = np.split(np.arange(len(t)), np.where(np.diff(t) > 10)[0] + 1)
    result = []
    imgs = np.array(imgs)
    for g in groups:
        when = np.average(t[g], weights=weights[g])
        local = imgs[g].copy()
        local[
            abs(local - np.nanmedian(local, axis=0))
            > 5 * np.array(noise)[g, None, None]
        ] = np.nan
        im = stack(local, weights[g])
        good = np.isfinite(im[46:75, 46:75]).all()
        if good:
            result.append((when, len(g), weights[g].sum(), im))
        else:
            print("incomplete", b, when, len(g), flush=True)
    return result


def at(im, xys):
    return map_coordinates(im, (xys[..., ::-1] + 60).T, order=1, cval=np.nan)


shifts = np.array(
    [
        (i, j)
        for i in range(-44, 45, 4)
        for j in range(-44, 45, 4)
        if np.hypot(i, j) > 12
    ]
)


def rank(value, v):
    v = v[np.isfinite(v)]
    med = np.median(v)
    mad = np.median(abs(v - med)) * 1.4826
    return dict(
        peak=value,
        scatter=mad,
        units=(value - med) / mad,
        higher=int((v >= value).sum()),
        n=len(v),
    )


def test(groups):
    t, n, w, ims = map(np.array, zip(*groups))
    yr = (t - 57170) / 365.25
    centers = anchor + yr[:, None] * pm

    def evaluate(points):
        vals = np.array(
            [at(im, p + np.vstack(([0, 0], shifts))) for im, p in zip(ims, points)]
        )
        score = np.average(vals, axis=0, weights=w)
        return score

    v = evaluate(centers)
    s = evaluate(np.tile(anchor, (len(t), 1)))
    r = evaluate(2 * anchor - centers)
    res = dict(
        frames=int(n.sum()),
        groups=len(n),
        dates=Time(t, format="mjd").isot.tolist(),
        counts=n.tolist(),
        moving=rank(v[0], v[1:]),
        fixed=rank(s[0], s[1:]),
        backward=rank(r[0], r[1:]),
        contrast=rank(v[0] - s[0], v[1:] - s[1:]),
    )
    return res


def difference(groups, phase):
    t, n, w, ims = map(np.array, zip(*groups))
    june = np.array([x.month == 6 for x in Time(t, format="mjd").datetime])
    yr = Time(t, format="mjd").jyear
    match = np.ones(len(t), bool) if phase == "all" else june == (phase == "June")
    early = match & (yr < 2017)
    late = match & (yr >= 2020)
    if not early.any() or not late.any():
        return {}, None
    before, after = [stack(ims[g], w[g]) for g in (early, late)]
    pos = [
        anchor + pm * (np.average(t[g], weights=w[g]) - 57170) / 365.25
        for g in (early, late)
    ]
    diff = after - before
    delta = at(diff, shifts + pos[1]) - at(diff, shifts + pos[0])
    z = at(diff, np.array(pos))
    return dict(
        early=int(n[early].sum()),
        late=int(n[late].sum()),
        positions=np.array(pos).tolist(),
        change=z.tolist(),
        contrast=rank(z[1] - z[0], delta),
    ), np.stack([before, after, diff])


def fit(groups):
    t, n, w, ims = map(np.array, zip(*groups))
    yr = (t - 57170) / 365.25
    # Cubic spline interpolation of the central 29 pixels.
    from scipy.ndimage import spline_filter

    coeff = np.array([spline_filter(im[46:75, 46:75]) for im in ims])

    def value(q):
        xy = anchor + q[:2] + yr[:, None] * q[2:]
        return np.array(
            [
                map_coordinates(z, (14 + p[::-1])[:, None], order=3, prefilter=False)[0]
                for z, p in zip(coeff, xy)
            ]
        )

    def run(vel, free=False, ww=w):
        def cost(q):
            return -np.average(value(q if free else np.r_[q, vel]), weights=ww)

        q = np.r_[0.0, 0.0, vel] if free else np.zeros(2)
        fit = minimize(
            cost,
            q,
            method="L-BFGS-B",
            bounds=[(-3, 3)] * 2 + ([(-0.85, 0.85)] * 2 if free else []),
        )
        return dict(values=fit.x.tolist(), score=-fit.fun)

    out = {k: run(u) for k, u in [("forward", pm), ("fixed", pm * 0), ("reverse", -pm)]}
    out["free"] = run(pm, True)
    samples = []
    for _ in range(150):
        ww = w * rng.multinomial(len(t), np.full(len(t), 1 / len(t)))
        samples.append(run(pm, True, ww)["values"])
    out["resamples"] = np.percentile(samples, [16, 50, 84], axis=0).tolist()
    return out


if __name__ == "__main__":
    out = {}
    maps = {}
    for b in (1, 2, 3, 4):
        groups = load(b, True)
        if not groups:
            continue
        result = dict(primary=test(groups), all_frames=test(load(b, False)))
        if b <= 2:
            result["dates"] = {}
            for name, cut in [
                ("before2017", lambda t: t < 57754),
                ("from2021", lambda t: t >= 59215),
            ]:
                subset = [g for g in groups if cut(g[0])]
                if subset:
                    result["dates"][name] = test(subset)
            result["fit"] = fit(groups)
            for phase in ["June", "winter", "all"]:
                result[phase], maps[str(b) + phase] = difference(groups, phase)
        out[b] = result
        print(
            b,
            result["primary"]["frames"],
            result["primary"]["moving"],
            result.get("all"),
            flush=True,
        )
    Path("motion.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    np.savez_compressed(
        "difference.npz", **{k: v for k, v in maps.items() if v is not None}
    )
