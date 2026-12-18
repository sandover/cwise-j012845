# Data and checks

The [IRSA SPHEREx archive](https://irsa.ipac.caltech.edu/Missions/spherex.html) supplied the level 2 images. We projected the optical track onto each image and fitted the point source response, catalog neighbors and a sloping background. The compressed tables include alternative backgrounds and offset positions. The central measurements appear in [spectrum.csv](data/spectrum.csv), including detector filenames and times. [Localization results](data/locate.json) compare the moving prediction, 2015 position, reversed motion and 2009 position in that order. The two detector subsets have distinct files but share some telescope pointings.

We averaged each reference spectrum in flux per unit frequency over each channel’s approximate width. We used 0.95–2.35 µm except 1.35–1.45 and 1.80–1.95 µm, where ground observations suffer strong atmospheric absorption. Each spectrum has one fitted brightness scale. Scores sum squared residuals divided by flux variances. Shared errors make these scores unsuitable as odds. The [season comparisons](challenge.json) carry both shape and scale from two seasons into the third. A [second comparison](metal.json) uses 108 common channels and published T and subdwarf spectra from [Burgasser et al.](https://doi.org/10.3847/1538-4357/adb39f).

## Catalog identity

The motion links CatWISE2020 (unWISE key `0213m455o0022454r02`), AllWISE J012845.06−450548.1, VHS DR7 473407684377 and DES DR2 1175002021. The joint position test used a 1″ grid.

Searches through December 14, 2026 included [UltracoolSheet](https://zenodo.org/records/15802304), SIMPLE and [SPIFF QR2](https://zenodo.org/records/19051216). We found no prior classification in the records checked. [Further checks on December 15](evidence/README.md#prior-identity-and-spectroscopy--december-15-2026) had incomplete coverage. These searches cannot establish priority.

The [metallicity comparison](metal.json) favors ordinary mid-T spectra overall. Mildly metal-poor examples remain plausible.

## Refit from extracted fluxes

The [image index](data/images.csv) links each flux by filename to a public IRSA Level 2 product. It includes 247 DR1 and 148 QR3 images. The earlier and additional extraction samples have 245 and 150 fluxes, respectively. These groupings differ from the release names. Their union covers 207 distinct observation IDs. The samples share 67 IDs across different detectors. In the wavelength-selected set, all 123 observation IDs and all 123 timestamps are distinct. Correlated calibration and background errors remain possible.

The [spectral replay](REPLAY.md) gives download commands and checksums for six SpeX archives and a published comparison table. The wider library includes repeated spectra and aliases. Counts describe file entries, and multiple entries can represent one object. The fit uses approximate passbands. The same 25 standards enter the full fit and withheld-season predictions. Each prediction selects the template within each family and estimates its amplitude using only the other two seasons.

## Distance checks

The [astrometry replay](astrometry/README.md) includes all measured positions, errors, archive identifiers and model assumptions. [Observing dates](data/dates.csv) include one combined September 2013 camera-test night and a 2009 VISTA position. [Position fits](data/fits.json) include camera, filter and atmospheric terms. [Direct pixel fits](data/pixels.json) use only calibrated DECam images, with positive flux per frame and a plane for sky background. The 19 qualified images pass a signal-to-noise threshold of four at both predicted and fitted centers. The 30-image set also includes weak frames. The two methods have different noise assumptions.

If the source shares the typical luminosity of the 64 comparison dwarfs, it would lie about 66 parsecs away and move across the line of sight at about 133 km/s. Both estimates depend on that luminosity assumption.

The [comparison table](data/analogs.csv) uses [UltracoolSheet](https://zenodo.org/records/15802304). Select infrared types 23–25 inclusive for T3–T5. The catalog sample excludes flagged multiples and requires fractional parallax errors below 10% and J and W2 errors below 0.18 mag. The geometric mean of the two photometric distances assumes comparable luminosity. The [velocity grid](data/speeds.csv) refits motion at each trial distance and projects the [Bensby et al. velocity model](https://www.aanda.org/articles/aa/pdf/2005/13/aa0332-04.pdf#page=17) onto the sky. Stellar population weights are illustrative. We lack a radial velocity and a secure population assignment.

## Artificial sources

We placed model sources on neighboring patches in each calibrated DECam image. We used the amplitudes from the joint fit and compared 15 and 125 milliarcseconds after refitting motion. The [matched simulation](data/injection.json) keeps the fitted widths. The [perturbed simulation](data/stress.json) varies widths by up to 15% at fixed flux and adds random alignment errors using Gaia uncertainties and a 20 milliarcsecond floor. Each list contains 100 trials. Each value is the score at 125 minus the score at 15. The observations give +4.90. Two of 100 perturbed nearby tracks and 86 of 100 perturbed distant tracks reach that value. Shared seasonal biases or source confusion could behave differently. These counts cannot give the probability of either distance.

![Artificial track comparisons](data/tracks.png)
