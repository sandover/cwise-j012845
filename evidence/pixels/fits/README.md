# FITS extracts for Richard Smart / Maximiliano Vega Aguilera

Per-observation object lists for **CWISE J012845.26-450548.0**, made 2026-12-18
following Richard Smart's spec (all objects on the chip in a 5'×5' square around
the target; columns x, y, errx, erry, ra, dec, mag; header object, MJD,
tarra/tardec). No example FITS was attached to his email in the copy we have,
so the written spec was followed exactly; extra columns/keywords are additions,
not substitutions.

## Contents

25 FITS binary tables, one per accepted observation Brandon measured
(repo sandover/cwise-j012845, `evidence/pixels/xy/frames.csv`, target_pass=True):
19 DES DECam (11 z, 8 Y), 4 DECam camera-test z (2013-09-19, raw, detector N2),
2 VISTA Hemisphere Survey J (2009-12-12). The repo itself only holds
target + reference-star centroids, so these were re-extracted from the archival
chip images (NOIRLab Astro Data Archive / VSA URLs in frames.csv; every
download verified against the repo's SHA-256).

| file | kind | band | MJD (UTC) | objects | box coverage | target mag |
|---|---|---|---|---|---|---|
| CWISE_J012845_VISTA_5440548_14_J.fits | VISTA_J_cutout | J | 55177.1946 | 92 | 1.00 | 19.32 |
| CWISE_J012845_VISTA_5440457_15_J.fits | VISTA_J_cutout | J | 55177.1988 | 96 | 1.00 | 19.37 |
| CWISE_J012845_DECam_236061_N2_z.fits | DECam_raw | z | 56554.3916 | 176 | 0.80 | 22.13 |
| CWISE_J012845_DECam_236062_N2_z.fits | DECam_raw | z | 56554.3923 | 167 | 0.81 | 22.11 |
| CWISE_J012845_DECam_236063_N2_z.fits | DECam_raw | z | 56554.3930 | 169 | 0.82 | 22.04 |
| CWISE_J012845_DECam_236064_N2_z.fits | DECam_raw | z | 56554.3941 | 187 | 0.82 | 22.15 |
| CWISE_J012845_DECam_247261_N29_Y.fits | DECam_calibrated | Y | 56592.2993 | 29 | 0.55 | 21.11 |
| CWISE_J012845_DECam_253466_N29_z.fits | DECam_calibrated | z | 56609.2263 | 102 | 0.57 | 22.33 |
| CWISE_J012845_DECam_255551_S28_Y.fits | DECam_calibrated | Y | 56614.2495 | 78 | 1.00 | 21.54 |
| CWISE_J012845_DECam_256709_S28_z.fits | DECam_calibrated | z | 56617.2378 | 200 | 1.00 | 22.37 |
| CWISE_J012845_DECam_274036_N24_Y.fits | DECam_calibrated | Y | 56671.0819 | 48 | 0.89 | 21.12 |
| CWISE_J012845_DECam_374873_N24_z.fits | DECam_calibrated | z | 56965.1190 | 180 | 0.92 | 22.20 |
| CWISE_J012845_DECam_470209_N16_Y.fits | DECam_calibrated | Y | 57267.4143 | 122 | 0.65 | 21.43 |
| CWISE_J012845_DECam_495008_N16_z.fits | DECam_calibrated | z | 57346.2199 | 135 | 0.66 | 22.40 |
| CWISE_J012845_DECam_566626_N23_Y.fits | DECam_calibrated | Y | 57623.3961 | 88 | 1.00 | 21.36 |
| CWISE_J012845_DECam_582114_N23_z.fits | DECam_calibrated | z | 57670.0602 | 150 | 1.00 | 22.20 |
| CWISE_J012845_DECam_675714_S24_Y.fits | DECam_calibrated | Y | 58004.3106 | 69 | 0.85 | 21.44 |
| CWISE_J012845_DECam_693036_S23_z.fits | DECam_calibrated | z | 58058.1113 | 176 | 1.00 | 22.02 |
| CWISE_J012845_DECam_706804_S4_z.fits | DECam_calibrated | z | 58111.1318 | 210 | 1.00 | 22.26 |
| CWISE_J012845_DECam_707178_S23_Y.fits | DECam_calibrated | Y | 58112.1465 | 138 | 1.00 | 21.23 |
| CWISE_J012845_DECam_776032_S24_z.fits | DECam_calibrated | z | 58382.2663 | 182 | 0.89 | 22.29 |
| CWISE_J012845_DECam_787738_N16_z.fits | DECam_calibrated | z | 58418.1661 | 233 | 1.00 | 22.14 |
| CWISE_J012845_DECam_803578_N24_z.fits | DECam_calibrated | z | 58468.1281 | 74 | 0.97 | 22.24 |
| CWISE_J012845_DECam_803884_N24_z.fits | DECam_calibrated | z | 58469.0513 | 96 | 0.96 | 22.11 |
| CWISE_J012845_DECam_803885_N24_Y.fits | DECam_calibrated | Y | 58469.0519 | 56 | 0.96 | 21.11 |

"Box coverage" is the fraction of the 5'×5' square that falls on that chip;
the target sits near a chip edge in several DES frames, so those squares are
truncated by the chip, as requested ("on a given chip").

## Columns and header

- `id`, `x`, `y` (1-based chip pixels; raw DECam includes prescan, matching
  the repo), `errx`, `erry` (formal fixed-width-Gaussian fit errors, pixels —
  they omit distortion/alignment/blend systematics), `ra`, `dec` (deg, image
  WCS; for the raw camera-test frames the repo's saved WCS headers, which
  include its coarse alignment), `mag`, `flux` (counts), `snr`, `is_target`.
- Header: `OBJECT` = target name, `MJD`/`MJD-OBS` (UTC), `TARRA`/`TARDEC`
  (target's measured position at that epoch, deg), `FILTER`, `EXPOSURE`,
  `DETECTOR`, `PROGRAM`, `EXPTIME`, `MAGZP`, `MAGCORR`, `PIXSCALE`,
  `BOXSIZE`, `COVERAGE`, plus the image WCS.
- Detection: local maxima on a PSF-smoothed image, refit with the repo's
  fixed-width Gaussian + plane on 15×15 stamps; kept at fit SNR ≥ 5.
  The target is force-included with the repo's centroid in every file
  (its DES SNR is 4.3–13, below 5 in three frames).

## Magnitudes — read this before using them

`flux = 2π · height · σx · σy` from the Gaussian fit; initially
`mag = MAGZP − 2.5 log10(flux)` with the header zeropoint (DES MAGZERO1/MAGZERO,
VISTA MAGZPT + 2.5 log10 EXPTIME). The archival headers are **not** on a common
system across pipeline versions: bright-star matching showed frame-to-frame
offsets up to ~1.2 mag (and no zeropoint at all in DES 470209 or the raw
camera-test frames). Each frame's mags were therefore tied per band by
bright-star matching (SNR>30, MAD ≈ 0.03 mag; offset in header `MAGCORR`),
anchored to DES 256709 (z), DES 255551 (Y) and VISTA 5440548 (J) header
systems — the ones closest to Gaia-based expectations for the reference stars.
Resulting target mags are consistent (z ≈ 22.0–22.4, Y ≈ 21.1–21.5, J ≈ 19.3),
but the **absolute zero is uncertain at roughly the 0.3 mag level** (Gaussian
flux vs total flux, anchor zeropoints). The `flux` column is the raw
measurement if Max wants to recalibrate. For astrometry, which is the point,
none of this matters.

## Verification

Every file was reopened and checked: required columns and header keys present,
exactly one target row matching the repo centroid exactly, all rows inside the
5'×5' square, finite mags, positive errors. Reference stars from the repo that
fall inside the square are all recovered, with positions agreeing to ≤0.021 pix.
