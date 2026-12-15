# Check the distance evidence in the original images

**The 30 calibrated DECam frames favor about 48 milliarcseconds of annual displacement.** That result depends on how the image profiles and astrometric calibration are modeled. This replay starts from detector images and saved profile widths. It does not infer a precise distance or settle the difference with the 20-night centroid model.

[Detector X,Y, reference stars and WCS headers](xy/) are available for all 36 frames. The pixel coordinates precede local sky registration.

## DECam

[Detector list and SHA-256 hashes](chips.csv) · [Exposure measurements and calibration](calibration.json) · [Gaia stars](gaia.json) · [Reference fits](../../data/pixels.json)

In a disposable copy, install [the dependencies](../../requirements.txt). Save each NOIRLab detector under its name in the list in a single directory. For the registration check put [six additional inputs](additional.json) there using their URL and path fields. These include the four September 2013 raw DECam detectors and two VISTA J pawprints from December 2009. The DECam examples below assume that directory is named in the shell variable `CHIPS`. The calculations use the script directory as their working directory.

```sh
cd evidence/pixels
python registration.py "$CHIPS"
python pixels.py "$CHIPS"
python injection.py "$CHIPS"
STRESS=1 python injection.py "$CHIPS"
```

1. `registration.py` starts from the supplied widths, times and candidate path, propagates 101 selected Gaia reference stars and measures local translations and target positions from the images. For the four engineering frames the replay uses the saved coarse Gaia shifts after correcting for prescan columns. A fresh local registration then measures the finer shift. All 36 target centers reproduce to within 0.1 milliarcsecond. Agreement checks the calculation. Common calibration biases remain possible. To regenerate the reference list use [the Gaia cone](https://gaia.ari.uni-heidelberg.de/cone/search?RA=22.18858&DEC=-45.09670&SR=.16&VERB=3), name the VOTable `J012845-gaia-wide.xml` and call `native.make_catalog` with its parent directory as a Path. The saved positions use reference epoch 2017.5. Check catalog version before comparing.
2. `pixels.py` verifies all detector hashes and refits a sky plane and positive source profile in each image with shared motion, calibration and parallax parameters. Compare the first 15 frames, 19 qualified frames selected from both groups, and all 30. The profiles use saved widths and registration. The 2013 raw engineering images and VISTA J used in the separate [astrometry analysis](../../astrometry/README.md) do not enter this fit.
3. `injection.py` tests 15 and 125 milliarcseconds using nearby sky patches, 100 trials at each value. [Matched trials](../../data/injection.json) favor the injected endpoint 97 and 96 times respectively. [Stress trials](../../data/stress.json) vary widths and add registration errors. They favor the injected endpoint 96 and 94 times. These simulations use the measured amplitudes and test two specific hypotheses. They do not represent the uncertainty of a general parallax measurement.

The three generated JSON files can be compared with the reference files under `data`. Numerical differences are possible across computing platforms. The cached detector replay reproduced the three files byte for byte.

## VISTA and 2MASS

Use the original archive URLs, filenames and hashes in the [first VISTA Ks record](../infrared/vista-ks-first.json), [second Ks record](../infrared/vista-ks.json) and [2MASS atlas list](../infrared/measurements.json). Save the two VISTA cutouts and nine 2MASS files in a directory named by `IR`. Use the basename of each 2MASS URL. The programs rewrite the saved infrared results, so use a copy.

```sh
python vista_ks.py "$IR"
python measure.py "$IR"
```

The Ks fit uses the same Gaia table and [four VHS standards](../infrared/vista-ks-calibrators.csv). The two Ks detections share one date. The combined 2MASS J limit is 16.78 Vega, too shallow to confirm the VISTA J measurement. The 2011 VISTA footprint test uses [saved survey metadata](../infrared/inventory.json) and [the earlier forecasts](../infrared/forecast.json). All 84 tested 2011 footprints missed the predicted path.

Credit the original NOIRLab DECam observations, ESA Gaia and the Gaia Data Processing and Analysis Consortium, ESO VHS and VISTA Science Archive, and the University of Massachusetts and IPAC/Caltech 2MASS survey funded by NASA and NSF.
