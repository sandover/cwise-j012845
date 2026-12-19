# CWISE J012845.26−450548.0 · Field catalogs

**[Download 25 FITS tables and their index](https://raw.githubusercontent.com/sandover/cwise-j012845/main/evidence/pixels/fits/CWISE-J012845-25.zip)** · [All exposures](index.csv) · [Source images and hashes](../xy/frames.csv)

Each file covers the part of a 5′ × 5′ square around the target recorded on one detector. The ZIP contains 2,970 rows across 25 images on 20 nights. Each image includes the target once. Field rows are candidate sources, including extended objects and possible artifacts. Rows in different exposures can represent the same object.

## Contents

| Images | Role |
|---|---|
| 19 calibrated DECam exposures, 11 z and 8 Y | Start here. Dark Energy Survey, 2013–2018 |
| Four raw DECam z exposures, N2 | One camera-test night, 2013 September 19. Analyze separately before combining |
| Two VISTA Hemisphere Survey J images | Two pointings on 2009 December 12. Pixel coordinates refer to the supplied cutouts |

The [11 weak exposures](weak/) are separate and excluded from the ZIP. Their target rows are forced fits below the original acceptance criteria. They add no claimed detections. The online index includes all 36 frames. The ZIP index includes only the 25 accepted frames.

## Columns and header

Read the binary table in extension 1, named `OBJECTS`. The primary and table headers both contain `OBJECT`, `MJD` (UTC epoch from the frame list), `TARRA` and `TARDEC` (measured target coordinates in degrees), `FILTER`, `EXPOSURE`, `DETECTOR` and `TARPASS`. The target is row 1 in FITS numbering. The table header includes the original image coordinate transformation.

```python
from astropy.io import fits

with fits.open("CWISE_J012845_DECam_256709_S28_z.fits") as hd:
    h, t = hd["OBJECTS"].header, hd["OBJECTS"].data
    target = t[t["is_target"]]
    field = t[~t["is_target"] & (t["flags"] == 0)]
    print(h["MJD"], target["x"], target["y"], len(field))
```

| Columns | Meaning |
|---|---|
| `x`, `y` | One-based detector pixels before distortion correction. Raw DECam includes the prescan. VISTA uses the 921 × 921 cutout grid |
| `errx`, `erry` | Formal centroid errors in pixels. They exclude shared registration, blending and distortion uncertainties |
| `ra`, `dec` | Degrees from the saved image WCS, including coarse alignment on the raw frames. Fit local registration separately |
| `mag`, `flux`, `snr` | Approximate magnitude, fitted Gaussian flux in counts, and fitted signal-to-noise ratio |
| `id`, `is_target`, `gaia_id` | File-local row number, target marker, and a text identifier for previously measured Gaia references only. Blank means unassigned |
| `fit_rms`, `flags` | RMS profile residual divided by local background scatter, and a sum of quality flags |

Start with unflagged field rows and match across exposures. A zero flag does not establish that a source is a stable star. Flags are 1 for `fit_rms` above five, 2 for a neighbor within three profile widths, 4 for reaching a supplied saturation threshold, 8 for a center within 15 pixels of an active edge, 16 for proximity to a masked column, and 32 for a weak target fit. Some inputs lack a saturation threshold.

## Field selection

The search uses local peaks in a Gaussian-smoothed image after subtracting a broader background. Seeds must exceed 3.5 robust background scatters. We fit a fixed-width Gaussian plus a plane on a 15 × 15 patch and keep finite positive fits with S/N ≥ 5 away from the optimizer boundary. Within 2.5 pixels, the target takes precedence, then the higher S/N fit. The target always retains its [published center and errors](../xy/centroids.csv), even below the field threshold. Neither detection completeness nor point-source classification is guaranteed.

The box uses east and north offsets within ±150″ of the target. `COVERAGE` estimates the fraction where a full patch fits on the active detector, sampled at 1″ intervals before masking stripes or bad pixels. Nine accepted images cover the entire box. The smallest usable fraction is 54%. Do not interpret missing coverage as a non-detection.

**Revision to the original catalogs.** The earlier raw N2 lists contained 359 peaks near column 60 where fitting windows crossed into prescan pixels. The new extraction requires the patch to stay inside DATASEC on those frames. It also masks seeds and centers within two pixels of column 300 on exposures 470209 and 495008 and column 90 on 255551 and 256709. These strips showed repeated peaks and anomalous pixel scatter. The masks can also remove genuine sources. Match by sky position, since row IDs change across reductions.

## Magnitudes — read this before using them

The Gaussian flux is 2π times fitted height times both profile widths. Magnitude is `MAGZP − 2.5 log10(flux)`. Each band uses a header anchor, 256709 for z, 255551 for Y and 5440548 for J. The J anchor includes the exposure-time term. Other frames use a median offset from mutual nearest matches within 1.5″, restricted to unflagged non-target sources above S/N 20 and clipped at the larger of 0.1 mag and three robust scatters. `MAGREF` identifies the anchor and `NZP` counts the matches. This reduction recomputes the offsets and stores the final zero point directly. Do not apply earlier corrections.

These are relative brightness estimates for matching. Profile loss, detector response, observing conditions and differences between filters limit absolute photometry. The raw camera tests warrant particular caution.

## Verification

The [offline check](check.py) tests the schema, frame identities, target rows and errors, sky projection, masks, photometry, reference matches, index and ZIP contents. All 137 in-field reference measurements on accepted frames match the earlier centers within 0.021 pixel. This checks consistency with the earlier reduction of the same images.

From the repository root after [setup](../../../REPLAY.md), run the following. Only extraction requires the 36 original images, saved under the filenames in [frames.csv](../xy/frames.csv). The [extractor](extract.py) verifies each SHA-256 before reading pixels. Use a new output directory.

```sh
python -I evidence/pixels/fits/check.py
python -I evidence/pixels/fits/extract.py /path/to/images /path/to/new-output
```

Run `check.py --package` from this directory with Python to regenerate the published index and ZIP from the checked tables. [Original archive credits](../../../README.md#sources-and-credit) · [Detector conventions](../xy/README.md) · [Parallax analysis](../../../astrometry/README.md)
