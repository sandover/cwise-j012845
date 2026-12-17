# Detector X,Y for CWISE J012845.26−450548.0

[Measured centers](centroids.csv) · [Image list and archive URLs](frames.csv) · [Gaia reference stars](references.csv) · [WCS headers](wcs/)

These are one-based pixel centers fitted on the images before applying the local sky correction. **The X,Y coordinates have no independent geometric distortion correction.** A [separate correction and test](distortion/) uses the archive WCS to rectify the pixels and checks registration against held-out Gaia stars. Use the original or rectified coordinates for each fit. Applying the WCS again to the rectified pixels would count distortion twice.

## Which measurements to use

Join the tables by exposure and read Gaia source IDs as strings. Start with program 2012B-0001 and target_pass True. The 19 DES images (11 z and 8 Y) span 2013–2018. The median fitted signal-to-noise ratio is 6.4. Test each band separately. The 11 other calibrated DECam images have weak target fits and should be excluded from a detection-only analysis.

Four raw engineering frames on N2 contribute one additional night. Two VISTA Hemisphere Survey J pawprints share one night in December 2009. Altogether 25 target measurements contribute to 20 nights. The 327 reference measurements represent 11 distinct stars. The tables cover the frames selected for astrometry, including the weak frames used for the full calibrated DECam pixel fit.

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
