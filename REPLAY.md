# Replay the spectral comparisons

Start in a clean checkout of this repository with Python and the packages in
[requirements.txt](requirements.txt). The verification step uses only Python's
standard library. It checks the released files, joins the central photometry to
both input tables, reconstructs the selected sample, and recalculates the
full-sample M, L, and T residual scores from the stored template predictions.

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
