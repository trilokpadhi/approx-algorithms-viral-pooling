# Exactly 300 public HCV sequence records

This dataset interprets the professor's requested limit as **300 sequence records**,
retaining the original eight specimens. The intended unit remains unconfirmed.
These are 300 haplotype records, not 300 patients or raw RNA reads.

Source: Kamila Caraballo Cortes (2019), [Zenodo DOI 10.5281/zenodo.3266795](https://doi.org/10.5281/zenodo.3266795),
licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Related study: [Janiak et al., Scientific Reports (2019)](https://doi.org/10.1038/s41598-019-49258-y).
The full eight-specimen source and original download checksums remain in
`data/public_hcv`. No source specimen identifiers represent newly identified people.

## Selection

Reserve one record per specimen, allocate the remaining records proportionally to
remaining source record counts by largest remainders, then uniformly sample without
replacement within each specimen using seed 300. Selection precedes evaluation.
The retained counts are 14, 62, 31, 21, 18, 5, 48, and 101 (total 300).
No source-frequency threshold or outcome-based selection is applied.

Normalize retained source frequencies within each specimen. The selection audit in
`samples.json` records retained frequency mass and every chosen source ID. This
renormalization changes the original distributions and can remove minor variants.

Strip original alignment gaps and realign only the selected 300 records using
MAFFT 7.526 (`--auto --thread 1`). The result has 180 columns and 296 distinct
strings. Alignment preserves all ungapped bases. One aligned string occurs in
multiple specimens. The data is reconstructed, error-corrected HVR1 haplotypes,
not raw FASTQ reads or experimentally pooled material.

## Reproduce

From the repository root, using committed data without an aligner or network:

```sh
python3 -m viral_pooling.limited_public
```

Recreate the subset and realign (requires MAFFT):

```sh
python3 -m viral_pooling.limited_public --prepare
```

Sampling uses 80 simulated observations per specimen per included pool, so each
replicate contains 1,040 observations even though the source has 300 records.
The result does not establish compliance with a limit of 300 patient specimens
or a limit of 300 simulated observations. Confirm the professor's intended unit.
