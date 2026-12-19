# Reproduce the analysis

Run from the repository root. The first command checks file hashes, reconstructs the spectral sample and verifies the M, L and T scores from saved predictions. The remaining checks need the packages below. Once installed, all five checks run offline.

```sh
python3 -I verify.py
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -I astrometry/check.py
python -I evidence/pixels/xy/check.py
python -I evidence/pixels/fits/check.py
python -I astrometry/refit.py
```

| Check | Expected result |
|---|---|
| `verify.py` | 395 measurements, 207 observation IDs, 123 selected |
| `astrometry/check.py` | Two original solutions and 15 forecasts |
| `evidence/pixels/xy/check.py` | 363 centers on 36 frames |
| `evidence/pixels/fits/check.py` | [25 accepted and 11 diagnostic FITS catalogs](evidence/pixels/fits/), including the downloadable ZIP |
| `astrometry/refit.py` | 21 positions and 39 comparisons under both calibration models |

## Choose a starting point

- **Detector measurements.** [Select frames and reference stars](evidence/pixels/xy/). [Rebuild the corrected pixels](evidence/pixels/xy/distortion/#reproduce) or [refit the parallax](astrometry/README.md#local-registration-test) from saved tables.
- **Figures.** Run `python -I astrometry/figures.py /path/to/output` to draw both astrometry figures from the released tables. The spectral plot uses `plot.py` in the workflow below.
- **Archive images.** [DECam, VISTA and 2MASS](evidence/pixels/README.md) and [SPHEREx and WISE](evidence/README.md#replay) have separate download and reduction instructions. The [image index](data/images.csv) lists the SPHEREx inputs.
- **Spectral templates.** The root scripts `compare.py`, `challenge.py` and `metal.py` produce [standard](results.json), [wider library](challenge.json) and [metallicity](metal.json) comparisons. The procedure below downloads the reference spectra.

## Replay the spectral comparisons

Run the fits in a temporary copy so the reference outputs stay available for
comparison. The code starts from the released per-detector fluxes and does not
remeasure pixels. See [Methods](METHODS.md) for the extraction and fit assumptions.

```sh
set -eu
python3 verify.py

replay=$(mktemp -d)
git archive HEAD | tar -x -C "$replay"
mkdir "$replay/references"
(
    cd "$replay/references"
    library=https://www.cass.ucsd.edu/~ajb/browndwarfs/spexprism/spectra
    for name in mdwarfstd ldwarfstd tdwarfstd ldwarf tdwarf subdwarf; do
        curl --fail --location --silent --show-error --output "$name.zip" \
            "$library/$name.zip"
    done
    curl --fail --location --silent --show-error --output apjadb39ff13.tar.gz \
        https://content.cld.iop.org/journals/0004-637X/982/2/79/revision2/apjadb39ff13.tar.gz
    tar -xOf apjadb39ff13.tar.gz dbf13.txt > dbf13.txt
    shasum -a 256 -c ../REFERENCE-SHA256SUMS
)
(
    cd "$replay"
    python3 challenge.py references data/measurements.csv.gz
    python3 metal.py references/dbf13.txt
    python3 plot.py
)
python3 verify.py --replay "$replay"
```

The six archives are from the [SpeX Prism Library](https://www.cass.ucsd.edu/~ajb/browndwarfs/spexprism/).
`challenge.py` runs `compare.py` first, then writes the held-out season fits and
broader SpeX comparisons. `metal.py` uses the Figure 13 supplement to
[Burgasser et al. (2025)](https://doi.org/10.3847/1538-4357/adb39f).
[REFERENCE-SHA256SUMS](REFERENCE-SHA256SUMS) identifies the exact public template
files used. A checksum mismatch indicates an input change worth checking before
comparing scores.

`verify.py --replay` compares fit outputs and their rankings with the saved
results, allowing small floating-point differences. The regenerated plot is at
`$replay/spectrum.png`. Font and rendering differences can change image bytes
across platforms.
