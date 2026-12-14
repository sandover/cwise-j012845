# Data and checks

The [IRSA SPHEREx archive](https://irsa.ipac.caltech.edu/Missions/spherex.html) supplied the level 2 images. We projected the optical track onto each image and fitted the point source response, catalog neighbors and a sloping background. The compressed tables include alternative backgrounds and offset positions. The central measurements appear in [spectrum.csv](data/spectrum.csv), including detector filenames and times. [Localization results](data/locate.json) compare the moving prediction, 2015 position, reversed motion and 2009 position in that order. The two detector subsets have distinct files but share some telescope pointings.

We averaged each reference spectrum in flux per unit frequency over each channel’s approximate width. We used 0.95–2.35 µm except 1.35–1.45 and 1.80–1.95 µm, where ground observations suffer strong atmospheric absorption. Each spectrum has one fitted brightness scale. Scores sum squared residuals divided by flux variances. Shared errors make these scores unsuitable as odds. The [season comparisons](challenge.json) carry both shape and scale from two seasons into the third. A [second comparison](metal.json) uses 108 common channels and published T and subdwarf spectra from [Burgasser et al.](https://doi.org/10.3847/1538-4357/adb39f).

## Refit from extracted fluxes

Install NumPy and Matplotlib. Obtain mdwarfstd.zip, ldwarfstd.zip, tdwarfstd.zip, ldwarf.zip, tdwarf.zip and subdwarf.zip from the [SpeX Prism Library](https://cass.ucsd.edu/~ajb/browndwarfs/spexprism/spectra/) in one folder. Extract dbf13.txt from the [published Figure 13 supplement](https://content.cld.iop.org/journals/0004-637X/982/2/79/revision2/apjadb39ff13.tar.gz). Run the integrity check before regenerating files. Results may vary slightly by software version. The following commands start with extracted photometry. The repository does not include the original detector images or a pixel extraction pipeline.

```sh
python3 verify.py
python3 challenge.py /path/to/library data/measurements.csv.gz
python3 metal.py /path/to/dbf13.txt
python3 plot.py
```

## Distance checks

[Observing dates](data/dates.csv) include one combined September 2013 camera-test night and a 2009 VISTA position. [Position fits](data/fits.json) include camera, filter and atmospheric terms. [Direct pixel fits](data/pixels.json) use only calibrated DECam images, with positive flux per frame and a plane for sky background. The 19 qualified images pass a signal-to-noise threshold of four at both predicted and fitted centers. The 30-image set also includes weak frames. The two methods have different noise assumptions.

The [comparison table](data/analogs.csv) uses [UltracoolSheet](https://zenodo.org/records/15802304). Select infrared types 23–25 inclusive for T3–T5. The catalog sample excludes flagged multiples and requires fractional parallax errors below 10% and J and W2 errors below 0.18 mag. The geometric mean of the two photometric distances assumes comparable luminosity. The [velocity grid](data/speeds.csv) refits motion at each trial distance and projects the [Bensby et al. velocity model](https://www.aanda.org/articles/aa/pdf/2005/13/aa0332-04.pdf#page=17) onto the sky. Stellar population weights are illustrative. We lack a radial velocity and a secure population assignment.

## Artificial sources

We placed model sources on neighboring patches in each calibrated DECam image. We used the amplitudes from the joint fit and compared 15 and 125 milliarcseconds after refitting motion. The [matched simulation](data/injection.json) keeps the fitted widths. The [perturbed simulation](data/stress.json) varies widths by up to 15% at fixed flux and adds random alignment errors using Gaia uncertainties and a 20 milliarcsecond floor. Each list contains 100 trials. Each value is the score at 125 minus the score at 15. The observations give +4.90. Two of 100 perturbed nearby tracks and 86 of 100 perturbed distant tracks reach that value. Shared seasonal biases or source confusion could behave differently. These counts cannot give the probability of either distance.

![Artificial track comparisons](data/tracks.png)
