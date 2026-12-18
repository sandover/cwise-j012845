# Measuring the distance to CWISE J012845.26−450548.0

Measure the source in J with the same camera at opposite phases of Earth's orbit. One visit helps locate it. Repeated visits separate steady motion from parallax. J is 18.63 Vega in VHS. The [acquisition table](data/forecast.csv) uses the [original position fit](astrometry/README.md#fit-and-forecast) and gives three paths for each visit, including annual parallax and fitted proper motion. Each coordinate is a prediction in ICRS axes at the given UTC time. Use sidereal tracking and avoid propagating the motion twice.

| Example at Paranal | Fitted RA (degrees) | Fitted Dec (degrees) | Annual factors east, north |
|---|---:|---:|---:|
| 2026 Dec 19, 01:00 UTC | 22.1903195 | −45.0963596 | −0.810, −0.550 |
| 2027 Jun 19, 10:00 UTC | 22.1904566 | −45.0963227 | +0.850, +0.565 |
| 2027 Dec 19, 01:00 UTC | 22.1904846 | −45.0963377 | −0.808, −0.555 |

For the first date, **01h 28m 45.677s, −45° 05′ 46.895″** is the position at 22:00 on December 18 in Chile. Its formal uncertainty is about 0.07″ per axis under the model with calibration allowances. The December 2009 VHS J position is about 7.2″ west and 1.4″ south. Check the local frame, nearby objects and blends. These are approximate acquisition coordinates. Refresh them using the [fit program](astrometry/README.md) and check visibility, pointing and instrument limits before observing.

## What the measurements can distinguish

The December 2026 acquisition paths for 15 and 125 mas are only 0.06″ apart after refitting the historical positions. In contrast, the **change in the annual component** between December and June is almost twice the parallax. Those example parallaxes would contribute shifts of about 30 and 250 mas, respectively, after removal of linear motion. A return visit the following December measures the steady motion over a year at similar annual phase.

Keep the same instrument, detector placement, filter, orientation and local reference field. Preserve individual dithered frames with times, detector configuration and calibration data. Fit the target and reference stars per exposure and check reference motions, distortion, color effects and inter-frame scatter. Report uncertainties in both coordinates and their covariance.

Running `python3 -I astrometry/check.py` checks all dates in the table and projects the annual factors perpendicular to the fitted origin and linear motion in both coordinates. With independent 10 mas errors per axis per visit, five visits through December 2028 give a formal parallax uncertainty of 4.56 mas. Starting in June 2027 gives 5.59 mas for four visits. These are design estimates. A seasonal calibration error can resemble parallax, and the actual precision requires field tests.
