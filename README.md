# CWISE J012845.26−450548.0

**A candidate mid-T brown dwarf moving 0.43 arcseconds per year.** CatWISE2020 already lists the source. The new evidence concerns its likely spectral type. Its distance remains uncertain, so we cannot yet tell how much of its apparent motion comes from proximity and how much from speed.

[Download field catalogs](evidence/pixels/fits/) · [Get the detector measurements](evidence/pixels/xy/) · [Check the analysis](REPLAY.md) · [Plan an observation](OBSERVING.md)

## What the data tell us

### The source moves east and slightly north

The [original position fit](astrometry/README.md) gives 420 milliarcseconds (mas) per year east and 79 north. The motion links the 2009 VISTA image pair to the later DECam observations. [WISE images](evidence/README.md#does-the-infrared-light-move-with-the-optical-source) provide a separate check.

![East and north offsets of the 21 positions from 2009 to 2018. The source moved about four arcseconds east.](astrometry/motion.png)

### The spectrum favors a mid-T dwarf

Of [395 SPHEREx measurements](data/spectrum.csv), 123 pass the wavelength cuts for comparison with ground-based spectra. The closest [standard](results.json) is T4. A [wider library](challenge.json) favors T4.5. In three tests, a T template fitted to two seasons predicted the third better than the M and L alternatives.

![SPHEREx fluxes compared with L and T templates, with prediction scores for each season](spectrum.png)

The [strongest match](data/locate.json) lies at the predicted position, but light six arcseconds north also favors a T spectrum. A [nearby source](evidence/README.md) could contribute. An independent spectrum covering 1–2.4 µm could test the classification.

### The distance remains open

Fitting the same 20 nights two ways gives **84 ± 34 mas** and **74 ± 34 mas** of parallax. In the second fit, leaving out one night at a time gives 46–92 mas. Fitting the image pixels directly gives lower values. These analyses share observations and cannot be averaged as independent measurements.

![Position fits give parallaxes from 74 to 86 mas. Direct pixel fits give 63 mas for 19 images and 48 mas for 30.](astrometry/parallax.png)

[Compare the fits](astrometry/README.md#local-registration-test) or [inspect the original images](evidence/pixels/README.md). Repeated J-band measurements with one camera at opposite points in Earth's orbit would help separate the annual shift from the steady motion.

## Reproduce the evidence

Run `python3 -I verify.py` from the repository root for a quick integrity and spectral score check. It needs only Python 3. The [reproduction guide](REPLAY.md) separates offline checks from steps that require archive downloads.

| Question | Start here |
|---|---|
| Which catalog records match? | [Identity and search limits](METHODS.md#catalog-identity) |
| How were the spectra compared? | [Methods](METHODS.md) and [tests for blending](evidence/README.md) |
| Can I fit the positions myself? | [Original and corrected coordinates, stars and headers](evidence/pixels/xy/) |
| Where should I point a telescope? | [Acquisition coordinates and observing dates](OBSERVING.md) |

## Sources and credit

[CatWISE2020](https://doi.org/10.3847/1538-4365/abd805) · [ESO VHS](https://doi.eso.org/10.18727/archive/57) · [NOIRLab DECam](https://astroarchive.noirlab.edu/) · [ESA Gaia](https://gea.esac.esa.int/archive/) · [SPHEREx DR1](https://doi.org/10.26131/IRSA678) · [SPHEREx QR3](https://doi.org/10.26131/IRSA662) · [SpeX Prism Library](https://www.cass.ucsd.edu/~ajb/browndwarfs/spexprism/) · [Burgasser et al. 2025](https://doi.org/10.3847/1538-4357/adb39f)

SPHEREx is a NASA-funded mission of JPL and Caltech. IRSA distributes its image products. Cite the original surveys and spectral libraries when reusing these comparisons. OpenAI Codex assisted with archive searches, analysis, code and writing.
