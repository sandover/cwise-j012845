# CWISE J012845.26−450548.0

**A candidate mid-T dwarf moving 0.43 arcseconds per year.** The source is already in CatWISE2020. Its near-infrared spectrum most closely matches a T4 standard. A T template predicted all three withheld observing seasons better than the M and L alternatives tested. The distance remains uncertain.

[Challenge the classification and replay image fits](evidence/README.md) · [Check the spectrum](REPLAY.md) · [Detector X,Y and reference stars](evidence/pixels/xy/) · [Distortion correction and tests](evidence/pixels/xy/distortion/) · [Refit the motion](astrometry/README.md) · [Find the target](OBSERVING.md) · [Trace the original images](data/images.csv)

![SPHEREx fluxes with L and T templates and scores for three held-out seasons](spectrum.png)

## What the data tell us

**Identity.** The motion links CatWISE2020 (unWISE key 0213m455o0022454r02), AllWISE J012845.06−450548.1, VHS DR7 473407684377 and DES DR2 1175002021. A [joint position test](data/locate.json) on a grid with 1″ spacing peaks at the moving prediction. A close blend remains possible. Searches through December 14, 2026, including [UltracoolSheet](https://zenodo.org/records/15802304), SIMPLE and [SPIFF QR2](https://zenodo.org/records/19051216), found no earlier classification in the records checked. This cannot establish priority.

**Classification.** Of [395 SPHEREx flux measurements](data/spectrum.csv), 123 at distinct observation IDs pass the wavelength cuts for ground-based comparison. The [best standard](results.json) is T4. A [wider library](challenge.json) favors T4.5. A [separate comparison](metal.json) favors ordinary mid-T spectra overall, though mildly metal-poor examples remain plausible. A spectrum from another instrument covering 1–2.4 µm could test the subtype and K-band shape.

**Distance.** A [fit to 21 positions on 20 nights](astrometry/README.md) gives 84 ± 34 milliarcseconds of parallax. [Registering the same images against Gaia with a local affine fit](astrometry/README.md#local-registration-test) gives **74 ± 34 mas**. Omitting one night at a time moves that estimate from 46 to 92 mas. A [direct fit to 30 calibrated DECam images](data/pixels.json), including weaker frames, gives a lower best value of 48 milliarcseconds. The analyses share observations. If this source matched the typical luminosity of [64 comparison dwarfs](data/analogs.csv), its distance would be about 66 parsecs and its transverse speed about 133 km/s. Neither is a measurement. [Assumptions and sensitivity tests](METHODS.md)

## Reproduce the evidence

Run from the root of a clean checkout. The first command needs only Python 3. It verifies file integrity and data selection, then reconstructs the three full-sample scores from the saved predictions.

```sh
python3 -I verify.py
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I astrometry/check.py
.venv/bin/python -I evidence/pixels/xy/check.py
.venv/bin/python -I astrometry/refit.py
```

The second check refits both astrometric models and checks 15 forecast positions. The last two commands check the detector coordinates and replay 39 comparisons under both calibration models. To regenerate template rankings and predictions, follow [the spectral replay](REPLAY.md). The fits start at extracted fluxes and reduced positions. The [image checks](evidence/README.md#replay) start from SPHEREx and WISE cutouts. The [two-source test](evidence/README.md#does-a-second-source-improve-the-pixel-fit) also replays the SPHEREx localization. [Reproduce the DECam, VISTA Ks and 2MASS measurements](evidence/pixels/README.md) including artificial-source tests.

## Sources and credit

[CatWISE2020](https://doi.org/10.3847/1538-4365/abd805) · [ESO VHS](https://doi.eso.org/10.18727/archive/57) · [NOIRLab DECam](https://astroarchive.noirlab.edu/) · [ESA Gaia](https://gea.esac.esa.int/archive/) · [SPHEREx DR1](https://doi.org/10.26131/IRSA678) · [SPHEREx QR3](https://doi.org/10.26131/IRSA662) · [SpeX Prism Library](https://www.cass.ucsd.edu/~ajb/browndwarfs/spexprism/) · [Burgasser et al. 2025](https://doi.org/10.3847/1538-4357/adb39f)

SPHEREx is a NASA-funded mission of JPL and Caltech. IRSA distributes its image products. Cite the original surveys and spectral libraries when reusing these comparisons. OpenAI Codex assisted with archive searches, analysis, code and writing.
