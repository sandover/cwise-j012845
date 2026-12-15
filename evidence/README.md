# Can another source imitate a mid-T spectrum?

**The candidate remains plausible. Light six arcseconds north also favors a T spectrum in all three seasons.** Its advantage is smaller than at the predicted position. Better angular resolution would help distinguish light from the same source entering neighboring measurements from a genuine blend. The proposed classification belongs to an object already in CatWISE2020.

## Test the spectrum away from the optical prediction

For each position I fit M, L and T dwarf standards to two SPHEREx seasons, choosing both the standard and its nonnegative scale from those two seasons. I predicted the third season without adjusting the fit, then repeated for each possible test season. The margin is the smallest weighted sum of squared errors among M, L and zero light minus that for T. A positive margin favors T. Scores use the reported flux errors. Channels can vary slightly between positions because of image coverage and wavelength cuts.

| Position relative to optical prediction | Channels | First season | Second | Third |
|---|---:|---:|---:|---:|
| Center | 123 | 7.92 | 14.71 | 16.56 |
| 6″ north | 121 | 4.57 | 2.13 | 9.31 |
| 6″ south | 123 | 0.94 | 0.85 | 1.93 |

At the two east and west positions 6″ away and at all eight more distant positions on a 24″ grid, the T family failed to win at least one season. Nearby positions share pixels and may include real flux from the source. [All positions and simulations](controls.json)

## How often do the fitted alternatives fool this test?

I simulated 5,000 spectra per row at the actual channel wavelengths and uncertainties. Each trial repeated template selection and scaling within the training seasons. The first noise model adds independent Gaussian noise with each measurement's quoted standard error. The second also adds one shared Gaussian deviate per season, scaled by the same channel errors. The latter deliberately stresses the fit. The two counts in each cell give trials winning all three seasons and trials also reaching the observed total margin of 39.19.

| Simulated input | Independent noise | With shared errors |
|---|---:|---:|
| Empty | 35 / 0 | 2 / 0 |
| Best fitting M | 7 / 0 | 5 / 0 |
| Best fitting L | 97 / 0 | 46 / 0 |
| Best fitting T (recovery check) | 4,392 / 2,757 | 1,270 / 712 |

The simulations condition on the observed best fits and the selected target. They omit blends, the original survey search, wavelength-dependent calibration biases and spectra outside this library. The tests share training data. These counts give no survey false-positive rate or probability of a T dwarf. [Code and seed](controls.py)

## Does the infrared light move with the optical source?

![WISE before and after images alongside their differences](wise/movement.png)

Five [DECam measurements](wise/anchor.json) predicted where to check WISE. W1 and W2 favor eastward rates of 0.447 and 0.421 arcseconds per year, respectively. In the [motion fits](wise/motion.json), the optical prediction beats both a stationary object and reverse motion with up to 3″ freedom per coordinate. The centers differ by about 1.4″ across bands. The fitted eastward motion has a central 68% range of 0.335–0.518″ per year in W1 and 0.322–0.454″ in W2 across 150 visit resamples.

Comparing 2010–2016 with 2020–2024, none of 500 nearby translations beats the combined seasonal fading and brightening contrast in either band. The winter-only W1 signal at the later position has the wrong sign. The 352 W1 and 362 W2 frames reuse the survey underlying CatWISE. These tests support motion but leave room for confusion. At a 3.8″ filtered Gaussian width, [artificial annual shifts](wise/sensitivity.json) distinguished 15 from 125 milliarcseconds in only 557 and 570 of 1,000 cases in W1 and W2. These filtered-image tests do not establish a distance.

## Other ways the inference could fail

- **Calibration.** [Changing Gaia reference stars](gaia/results.json) moves the 20-night parallax by up to 19 milliarcseconds with free calibration terms. Dropping December 17, 2018 lowers the median-registration result from 80 ± 39 to 38 ± 50 milliarcseconds. See also the [pixel check](gaia/pixel-check.json).
- **Unresolved pairs.** In [114,512 L+T combinations](binaries/pairs.json) from [UltracoolSheet 2.1.0](https://zenodo.org/records/15802304), the best pair scores 2.25 compared with 0.80 for a single T using VHS J and H and CatWISE W1 and W2. I fit a common distance with 0.12 magnitude added in quadrature per band. Alternative neighbor corrections and a larger error floor also favor a single T. These comparisons cannot exclude a binary.
- **Earlier infrared light.** Two December 12, 2009 [VISTA](infrared/vista-ks-first.json) [exposures](infrared/vista-ks.json) recover faint Ks light within 0.24″ of the J position. They share a night. The [2MASS J limit](infrared/measurements.json) of 16.78 magnitudes is too shallow to test the VISTA brightness of 18.63.
- **Prior classification.** [Position checks](search/prior.json) cover UltracoolSheet and the [Backyard Worlds table](https://content.cld.iop.org/journals/1538-3881/171/6/341/revision2/ajae5b60t1_mrt.txt). The [additional comparisons](search/comparisons.json) include [Casewell](https://arxiv.org/abs/2612.00379), [Honaker](https://github.com/easton-honaker/HONA26_BYW) and [SPIFF QR2](https://zenodo.org/records/19051216). None identified an earlier classification through December 14, 2026. [Inventory](infrared/inventory.json) and [additional archive checks](search/checks.json) document coverage limits. Gemini, legacy IRTF, raw Subaru and unlisted spectra remain possible sources. A deeper independent spectrum and additional same-camera astrometry are especially useful.

## Replay

Install the [requirements](../requirements.txt). For the spectral extraction, save the 409 [IRSA cutouts](spx/cutouts.csv) under the filenames in the table in a separate directory. Check their SHA-256 values. The URLs request 0.028° cutouts centered on the optical prediction. Each fit uses the detector response and noise map stored in the FITS file. A [CatWISE2020 neighborhood](spx/neighbors.csv) supplies nearby sources with W2 signal-to-noise at least four and magnitude at most 18. Adopt zero motion for neighbors below four times the quoted motion uncertainty. [Extraction](spx/extract.py) recomputes the central and offset measurements and checks wavelengths, fluxes and errors against both compressed flux tables. Fourteen files contribute offset fits only, leaving 395 central fluxes. Use `--subset` for partial coverage.

```sh
python evidence/spx/extract.py /absolute/path/to/cutouts new-fits.csv
```

Use a disposable copy because the fit scripts rewrite outputs. The spectral controls need NumPy and the three standard archives mdwarfstd.zip, ldwarfstd.zip and tdwarfstd.zip from the [SpeX Prism Library](https://www.cass.ucsd.edu/~ajb/browndwarfs/spexprism/spectra/). Put them in references at the repository root. The binary comparison takes the UltracoolSheet main table CSV.

```sh
python -I evidence/controls.py references data/measurements.csv.gz
(cd evidence/binaries && python pairs.py /absolute/path/to/Main.csv)
```

For WISE use the [IRSA single-exposure URLs](wise/forecast.csv), saving each cutout under its file column in a separate directory. Check [SHA-256 values](wise/hashes.jsonl) before reducing. All 919 file hashes matched the cached IRSA cutouts in this replay. The main fit requires positive frame quality, positive South Atlantic Anomaly separation and Moon separation over 20 degrees. The scripts filter the images, register them on the same sky grid, combine visits separated by gaps over ten days and compare motion hypotheses. The plot alone works from the released arrays.

```sh
cd evidence/wise
python images.py /absolute/path/to/cutouts
python motion.py /absolute/path/to/cutouts
python sensitivity.py /absolute/path/to/cutouts
python plot.py
```

Tested with Python 3.13, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. The Gaia, VISTA, 2MASS and prior-search files are saved results. The spectral controls start from extracted fluxes. The WISE replay starts from archive pixels. WISE and NEOWISE data come from NASA/IPAC IRSA. The source measurements and catalog work belong to their original survey teams.
