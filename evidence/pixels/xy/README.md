# Detector X,Y for CWISE J012845.26−450548.0

**[Get a FITS table for each exposure](../fits/)** for the target and surrounding sources. The smaller tables below contain only the target and selected reference stars.

**Start with the 19 Dark Energy Survey images.** The table below links the original measurements, corrected pixels and sky positions for the same target. No image downloads are needed to fit the positions.

| Task | Files | What to use |
|---|---|---|
| Select exposures | [Frame list and archive URLs](frames.csv) | Filter on `program = 2012B-0001` and `target_pass = True` for the 19 images |
| Fit your own registration | [Original centers](centroids.csv), [Gaia stars](references.csv), [WCS headers](wcs/) | One-based pixel columns `x`, `y`. Each header is named by exposure |
| Use the archive distortion model | [Rectified centers](distortion/rectified.csv), [registration tests](distortion/) | Fit a local transformation to `x_rect`, `y_rect`. Applying the WCS again would count distortion twice |
| Start from sky positions | [Original](../../../astrometry/positions.csv), [local Gaia fit](../../../astrometry/corrected_positions.csv) | Both tables use the same epochs, uncertainties and parallax factors |
| Check the parallax | [Fit description](../../../astrometry/README.md), [script](../../../astrometry/refit.py), [sensitivity tests](../../../astrometry/sensitivity.csv) | Run `python -I astrometry/refit.py` from the root after [setup](../../../REPLAY.md) |

Join measurements to frames by `exposure`. Join the two pixel tables by `exposure` and `source`. The target has source `target`. Read Gaia identifiers as strings to keep every digit.

## Which measurements to use

| Images | Count | Contribution to the position fit |
|---|---:|---|
| Dark Energy Survey (DES), 2013–2018 | 19 | 11 z and 8 Y positions. Median fitted signal-to-noise ratio 6.4 |
| DECam camera test on detector N2 | 4 | One combined position on September 19, 2013 |
| VISTA Hemisphere Survey, J band | 2 | Two camera pointings (pawprints) combined on December 12, 2009 |
| Other calibrated DECam frames | 11 | Weak target fits. Used only in the [30-image pixel analysis](../README.md) among these distance fits |

The 25 accepted measurements yield **21 positions on 20 nights**. Two DES filters share December 17, 2018. Test each band separately and check the effect of excluding the camera test. The 327 reference measurements come from 11 distinct stars.

## Reading the coordinates

- x and y give FITS columns and rows, starting with pixel center (1, 1). For raw DECam images these include the prescan. Their WCS reference pixels include the active-area offset and the saved coarse alignment.
- VISTA coordinates are local to 921 × 921 cutouts. Match the frame IDs 5440548 and 5440457. The detector column uses the FITS keyword ESO DET CHIP NO (14 and 15). The filename labels and the [position table](../../../astrometry/positions.csv) use 15 and 16 respectively. Use the supplied cutout URLs and headers to avoid an indexing error.
- The fit uses a fixed-width Gaussian and a plane on a 15 × 15 pixel patch. The target seed includes the local median registration. The centroid can move up to 2.5 pixels per axis from the seed. sigma_x and sigma_y are formal fit errors in pixels. They omit distortion, alignment uncertainty, blends and color effects. A target passes if both snr_fixed at the seed and snr_fit at the fitted center reach four.
- The Gaia DR4 reference table includes catalog positions, reference epoch, motion, parallax, G magnitude and BP−RP color. pmra includes cos(declination). See the [reference selection and sky fit](../../../astrometry/README.md).
- frames.csv gives UTC MJD, image size, filter, Gaussian widths in pixels and SHA-256 of the **archive input**, including the original raw files. Each text header in wcs/ is a celestial WCS serialized by Astropy. The maximum replay discrepancy is a check against the saved reduction using the same model. It does not measure astrometric accuracy.

## Reproduce the tables

From the repository root, install [requirements.txt](../../../requirements.txt). The first command checks all centers against the saved reduction without downloading images. The second refits the 36 images in the input directory. Save the files from the url column under the names in the file column. The exporter checks their hashes, reuses the saved seeds, reference selection, coarse shifts and profile widths, and writes the tables and headers into a separate output directory.

```sh
python -I evidence/pixels/xy/check.py
python evidence/pixels/export_xy.py /path/to/images /path/to/new-output
```

See the [pixel replay](../README.md) to repeat the registration procedure. Image sources are the [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) and the [VISTA Science Archive](https://vsa.roe.ac.uk/).
