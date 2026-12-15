# Astrometry of CWISE J012845.26−450548.0

The 21 reduced positions from 20 UTC nights fit a parallax of **83.69 ± 33.56 mas** with calibration allowances and **79.80 ± 38.89 mas** with free calibration terms. The measurements establish motion of approximately 0.42 arcsec per year. The nominal parallax depends on image selection and calibration, so these data leave the distance uncertain.

## Measurements

[Individual image X,Y and reference stars](../evidence/pixels/xy/) are available before combining frames into positions.

[positions.csv](positions.csv) gives the exposure midpoint or combined epoch in UTC and MJD, the archive exposure IDs, detector identifiers, band, two sky offsets, their standard errors and the two dimensionless parallax factors. East is ΔRA cos(Dec) and north is ΔDec, both in milliarcseconds from ICRS (22.1885805°, −45.0967005°).

- The VISTA J position combines pawprints 5440548 and 5440457, respectively `v20091211_00339_st.fit` and `v20091211_00347_st.fit`. The table gives the physical detector numbers. The VSA cutout form indexes their extensions as 14 and 15. The overlapping tile reuses exposures from the same night. [VISTA Science Archive](https://vsa.roe.ac.uk/)
- The September 19, 2013 position combines four raw DECam z exposures on detector N2. The reduction measures each frame with a 1.8-pixel profile width and combines positions with inverse-variance weights. It takes the larger of the nominal combined error and the frame scatter divided by two and retains the largest per-frame registration error.
- The other DECam positions are individual z and Y image measurements, each with signal-to-noise of at least four at both the predicted and fitted center. The archive keys are the FITS `EXPNUM` and `DETPOS` values. [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/)

The image reduction used local Gaia DR4 reference stars propagated to each exposure using catalog motion and parallax. It subtracted the median local offset between measured and propagated reference positions. The uncertainty model uses the larger of formal centroid error and the robust scatter from artificial sources planted in nearby image patches, with the registration error and a 20 mas floor added in quadrature. The supplied uncertainties include these contributions. The replay starts at this reduced table. The supplied table is enough to run it. [Gaia reference field](https://gaia.ari.uni-heidelberg.de/cone/search?RA=22.18858&DEC=-45.09670&SR=.16&VERB=3)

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

Use Python 3 with NumPy and Astropy. Run from the repository root.

```sh
python -m pip install numpy astropy
python astrometry/replay.py
python astrometry/replay.py --utc 2027-06-19T10:00:00
```

The script prints the fit, the east and north motion, and the forecast with its covariance. It also computes the annual factors from Astropy's built-in Earth ephemeris and checks them against the table. Per-row differences below 0.001 accommodate the combined epochs. The fitted model uses the tabulated factors and the forecast uses the ephemeris at the requested date. The replay uses no network at runtime.
