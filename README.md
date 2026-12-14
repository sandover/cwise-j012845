# A candidate mid-T dwarf in the southern sky

**CWISE J012845.26−450548.0 moves about 0.42 arcseconds each year. Its infrared spectrum most closely resembles a T4 standard.** A T dwarf spectrum predicted the observations in each of three seasons better than the M or L alternatives we tested.

![Observed flux and predictions for withheld seasons](spectrum.png)

## What the evidence supports

The source appears in CatWISE2020 (unWISE key 0213m455o0022454r02), VHS DR7 (473407684377) and DES DR2 (1175002021). The earlier AllWISE position J012845.06−450548.1 agrees with the motion. We found no earlier published classification in the records checked through December 14, 2026. Those searches cannot establish priority. We propose a candidate spectral classification of a cataloged source.

The [395 SPHEREx measurements](data/spectrum.csv) include 123 usable for the main comparison with ground-based standards. The peak in a joint position search lies on the predicted moving position to within the 1″ grid spacing. An expanded library favors T4.5. Comparisons with metal-poor objects favor ordinary mid-T spectra overall, with some mild subdwarfs close behind. [Methods and checks](METHODS.md)

The distance remains uncertain. A fit to 20 nights gives 84 ± 34 milliarcseconds of parallax. Fitting 30 calibrated DECam images directly gives a lower best fit of 48 milliarcseconds. The analyses share observations. The object would lie about 66 parsecs away if it resembled the median of 64 comparison dwarfs in brightness. At that distance it would move across the line of sight at about 133 km/s. Both values depend on that assumption.

## Independent checks

An independent 1–2.4 µm spectrum could test the subtype and the shape of the K band. Infrared positions from the same camera around June and December can separate proper motion from annual parallax. The [pointing estimates](data/forecast.csv) show three hypotheses for the amplitude. Use these for acquisition only.

Run `python3 verify.py` with standard Python to check file integrity and reproduce the score comparison. The [analysis instructions](METHODS.md) explain how to refit the spectra with external templates.
