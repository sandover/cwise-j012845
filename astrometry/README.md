# Astrometry of CWISE J012845.26−450548.0

**The source moves 0.43 arcseconds per year. Its distance remains uncertain.** The original fit with calibration allowances gives 419.7 mas per year east and 79.2 north, or 427.1 in total. The annual parallax is harder to isolate from calibration errors.

[Detector measurements](../evidence/pixels/xy/) · [Position tables and results](#local-registration-test) · [Forecast](#fit-and-forecast) · [Run the fit](#replay)

## Local registration test

The parallax depends more on which nights we use than on which reference stars we use. These are alternative reductions of the same data. The [original positions](positions.csv) remain the basis of the published acquisition forecasts.

| Positions used | Gaussian calibration (mas) | Free calibration (mas) |
|---|---:|---:|
| Original, median shift | 83.69 ± 33.56 | 79.80 ± 38.89 |
| Rectified, local affine fit | 74.43 ± 33.56 | 72.93 ± 38.89 |
| Rectified, excluding the 2013 camera test | 85.67 ± 35.54 | 86.69 ± 41.51 |
| Rectified, 19 DES images alone | 85.74 ± 36.85 | 86.69 ± 41.51 |

![Comparison of position fits with two direct pixel fits](parallax.png)

The two diamonds are [direct pixel fits](../evidence/pixels/README.md) to calibrated DECam images. The 30-image fit includes 11 weak frames. The other three points use the Gaussian calibration model.

The original sky reduction already used the image headers. For the [alternative positions](corrected_positions.csv), we start with [rectified pixels](../evidence/pixels/xy/distortion/rectified.csv). We propagate Gaia stars to each exposure and project them onto the same tangent plane as the rectified coordinates. A separate affine fit per image allows translation, rotation, scale and shear. We give the reference stars equal weight and exclude the target. We convert the fitted target position back to the original east and north convention before combining exposures.

The two VISTA images use inverse formal variance per axis. The four engineering images use the larger of the formal error and the scatter from injected sources per axis before inverse-variance weighting. We keep the original epoch errors and parallax factors fixed to isolate the effect of registration. This explains why the formal uncertainties on the full sample stay the same. The [held-out star errors](../evidence/pixels/xy/distortion/) measure registration accuracy. The target is fainter.

**Which observations matter?** Under Gaussian calibration, changing only the 2013 engineering night lowers the original estimate by 7.34 mas. Changing only DES raises it by 1.01 mas. With all images re-registered, dropping September 2, 2015 gives 46.42 mas and dropping September 21, 2018 gives 92.04 mas. Omitting each Gaia star in turn across all images gives 73.70–74.66 mas. These ranges describe sensitivity to selection. They are not confidence intervals.

[All 39 comparisons](sensitivity.csv) include both calibration models. The data chi-square columns exclude calibration penalties. Each omitted night removes every measurement on that UTC date. Each omitted star uses its Gaia identifier as text. The equal-weight test changes only the weights within the two combined epochs.

From the repository root, run `python -I astrometry/refit.py` to verify both tables offline. Add `--output /path/to/new-directory` to regenerate them separately. The [script](refit.py) checks the original weighted positions and the target shifts in the detector diagnostics before refitting.

## Measurements

![The source moves east and north between 2009 and 2018](motion.png)

The axes use different scales. The points show the measured offsets before fitting camera and filter terms.

[positions.csv](positions.csv) gives the exposure midpoint or combined epoch in UTC and MJD, the archive exposure IDs, detector identifiers, band, two sky offsets, their standard errors and the two dimensionless parallax factors. East is ΔRA cos(Dec) and north is ΔDec, both in milliarcseconds from ICRS (22.1885805°, −45.0967005°).

- The VISTA J position combines pawprints 5440548 and 5440457, respectively `v20091211_00339_st.fit` and `v20091211_00347_st.fit`. The table gives the physical detector numbers. The VSA cutout form indexes their extensions as 14 and 15. The overlapping tile reuses exposures from the same night. [VISTA Science Archive](https://vsa.roe.ac.uk/)
- The September 19, 2013 position combines four raw DECam z exposures on detector N2. The reduction measures each frame with a 1.8-pixel profile width and combines positions with inverse-variance weights. It takes the larger of the nominal combined error and the frame scatter divided by two and retains the largest per-frame registration error.
- The other DECam positions are individual z and Y image measurements, each with signal-to-noise of at least four at both the predicted and fitted center. The archive keys are the FITS `EXPNUM` and `DETPOS` values. [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/)

The image reduction used local Gaia DR4 reference stars propagated to each exposure using catalog motion and parallax. It subtracted the median local offset between measured and propagated reference positions. The uncertainty model uses the larger of formal centroid error and the robust scatter from artificial sources planted in nearby image patches, with the registration error and a 20 mas floor added in quadrature. The supplied uncertainties include these contributions. The original replay starts from this table. [Gaia reference field](https://gaia.ari.uni-heidelberg.de/cone/search?RA=22.18858&DEC=-45.09670&SR=.16&VERB=3)

## Fit and forecast

The fit has a common east and north position at MJD 57170, a linear proper motion in both coordinates and a single annual parallax. It also fits two position offsets each for VISTA J and DECam Y, using DECam z as the reference, and one atmospheric color coefficient each for DECam Y and z. Each color coefficient multiplies a vector toward zenith with length equal to the tangent of the zenith distance. The script gets that vector from the Cerro Tololo observing geometry. For the fit with allowances, the Gaussian standard deviations are 45 mas per VISTA coordinate, 40 mas per Y coordinate and 40 mas per unit refraction vector in each DECam band. The free fit removes those allowances.

With the Gaussian calibration allowances, the model gives the following geocentric coordinates in ICRS axes at 2026-12-19 01:00 UTC. The two fixed-parallax rows each refit the position, proper motion and calibration terms at the stated parallax.

| Parallax | RA (deg) | Dec (deg) | East, north 1σ (mas) |
|---|---:|---:|---:|
| Fitted | 22.190319505 | −45.096359591 | 70, 69 |
| 15 mas | 22.190334110 | −45.096360582 | 68, 69 |
| 125 mas | 22.190310724 | −45.096358995 | 68, 69 |

The free fit forecasts (22.190306843°, −45.096359607°) at the same time with marginal standard errors of 86 and 88 mas. The position covariance propagates the fitted parameters and the quoted measurement errors under each model. Coordinates include annual displacement and omit observatory-specific refraction and aberration corrections. The digit count allows numerical comparison. Use these estimates for acquisition. As a distance test, the two fixed-parallax paths differ by only about 60 mas at that time with Gaussian allowances. Repeated same-camera measurements across opposing parallax phases would separate annual motion from the steady drift.

The model treats the quoted errors of different coordinates and exposures as independent. Shared calibration errors, a persistent unresolved blend and faint-source selection can affect the result. The four raw September exposures and the VISTA pair each contribute one position. The free fit can absorb the only VISTA J epoch into its camera offset. Because the two calibration fits use the same positions, their uncertainties describe alternative fits to the same evidence.

## Replay

After [setup](../REPLAY.md), run from the repository root.

```sh
python astrometry/replay.py
python astrometry/replay.py --utc 2027-06-19T10:00:00
```

The script prints the fit, the east and north motion, and the forecast with its covariance. It also computes the annual factors from Astropy's built-in Earth ephemeris and checks them against the table. Per-row differences below 0.001 accommodate the combined epochs. The fitted model uses the tabulated factors and the forecast uses the ephemeris at the requested date. The replay uses no network at runtime.
