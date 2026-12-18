# Local distortion correction for CWISE J012845.26−450548.0

**On 19 DES images, the median error for a withheld reference star fell from 16.3 to 8.8 mas** when we applied the archive distortion model before a local affine fit. The original sky reduction already used this model with a simpler alignment and gave 10.0 mas in the same test. The target is fainter than the reference stars.

[Original measurements and selection](../README.md) · [Corrected X,Y](rectified.csv) · [Held-out stars](held_out.csv) · [Per-image results](diagnostics.csv) · [Reproduction script](rectify.py)

[Parallax fits and sensitivity to individual nights](../../../../astrometry/README.md#local-registration-test)

## Reproduce

From the repository root after [setup](../../../../REPLAY.md), run the script in a fresh directory. It reads only the [released tables and headers](../). The three output files are `rectified.csv`, `held_out.csv` and `diagnostics.csv`.

```sh
xy="$PWD/evidence/pixels/xy"
output=$(mktemp -d)
(cd "$output" && python -I "$xy/distortion/rectify.py" "$xy")
echo "$output"
```

## Coordinates and checks

In rectified.csv, x and y are original one-based pixel coordinates. x_rect and y_rect are local pixels for each exposure. Use the supplied detector IDs and cutout conventions. Keep Gaia identifiers as strings. Join to the original centroids for signal to noise and formal errors in original pixels. Retain the original frame selection. The weak group is for diagnostics only.

We map each original center through the header WCS (DECam TPV or VISTA ZPN) to a tangent plane centered on 22.1885805°, −45.0967005°. We invert the local linear derivative at that fixed point to express the result in the original pixel scale and orientation there. This removes the nonlinear part while retaining a separate grid per image. Fit a linear transformation with translation between grids. Never apply the original WCS again to rectified coordinates. Inverting the mapping recovered the inputs within 0.000001 pixel. That checks arithmetic only.

We advance Gaia stars from their stated epochs using proper motion and first-order annual parallax from Earth's barycentric position. We omit one star per exposure in turn, fit the others with equal weights and predict the omitted position. The target never enters the fit. held_out.csv gives radial errors in milliarcseconds (mas). The target_change columns measure how far the target solution moves when that star is omitted. diagnostics.csv gives per-image medians and the separation between the two header-based target estimates in mas.

## Median held-out radial error (mas)

| Set | Images | Tests | Original pixels + affine | Rectified pixels + affine | Header + median shift |
|---|---:|---:|---:|---:|---:|
| DES z | 11 | 100 | 15.5 | 7.9 | 8.2 |
| DES Y | 8 | 70 | 19.0 | 11.2 | 12.2 |
| DES combined | 19 | 170 | 16.3 | 8.8 | 10.0 |
| VISTA J | 2 | 12 | 39.3 | 12.5 | 54.0 |
| DECam engineering | 4 | 36 | 25.1 | 10.0 | 177.2 |
| Weak target fits | 11 | 109 | 25.8 | 19.6 | 27.8 |

Affine fits allow translation, rotation, scale and shear. The median shift approximates the earlier sky reduction on this common tangent plane. Rectification improved the per-image median over original pixels with the same affine fit in 19 of 19 DES frames. The rectified affine fit beat the header plus shift in only 10 of 19. Their median target separation was 3.8 mas for DES, 27 mas for VISTA and 140 mas for engineering images. Investigate the engineering night separately before combining instruments.

Only 11 distinct preselected stars recur across the full sample. Both VISTA exposures share a night and have six reference stars each. The engineering frames also share a night. These tests probe local registration. They cannot establish precision for the much fainter target, rule out color-dependent shifts, or establish a distance.
