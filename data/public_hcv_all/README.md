# Full public HCV HVR1 dataset

Source: Kamila Caraballo Cortes (2019), [Zenodo DOI 10.5281/zenodo.3266795](https://doi.org/10.5281/zenodo.3266795).
Related study: Janiak et al. (2019), [Scientific Reports](https://doi.org/10.1038/s41598-019-49258-y).
Source license: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Raw files are redistributed with attribution. They contain public specimen-file
identifiers and viral sequences; no attempt is made to identify people.

## All files, no subsampling

- 101 source specimen files, including the source file ending in `.fas`.
- 57 filenames label genotype 1 and 44 label genotype 3. These labels are source metadata, not independently inferred genotypes.
- 1,584 FASTA headers plus two headerless single-sequence files: **1,586 sequence entries** total.
- 1,544 distinct aligned strings; 19 strings occur in more than one specimen file.
- Ungapped sequences: 167–179 bases. Full-cohort alignment: **221 columns**.
- Original source download size: 357,208 bytes.

The earlier count of 1,584 was a FASTA-header count and missed the two
headerless entries. Every source specimen and sequence entry is included here.
This is not 1,586 patients: the design uses 101 specimen-file IDs. We do not
infer whether differently named specimens represent independent individuals.
The eight-specimen and 300-record subsets remain separate historical experiments.

## Audited source-format exceptions

Raw source bytes are unchanged and verified against Zenodo MD5 plus local
SHA-256 checksums. Normalized inputs use these explicit exceptions:

- `27GR` and `34GR`: each source file contains a single headerless sequence.
  Give it an internal header, remove whitespace, and uppercase its bases.
  Its normalized within-file weight is one because it is the sole sequence.
  This does not assert that no additional variants existed biologically.
- `94GR`: the `.fas` source uses `_ave_reads_<count>_<percentage>` header
  notation rather than `freq=`. Read the trailing percentages and normalize
  within specimen, consistently with other files. These percentages sum to
  97.67 before normalization. No missing variants or counts are invented.

For all other source files, parse the original `freq=` percentages. Keep all
provided variants, strip alignment gaps, and realign all 1,586 entries together
using MAFFT 7.526 (`--auto --thread 1`). No additional frequency cutoff is applied.
The normalized FASTA uses unique internal IDs and source mappings in `samples.json`.
The metadata retains source percentage values, including explicitly assumed
100% weights for the two single-entry files, and documents the exceptions.

These are reconstructed HVR1 sequence variants from a public study, not raw
sequencer reads or laboratory-produced pools. The alignment length changes
when both genotype groups are aligned together. Alignment columns include gaps.
All input variants are retained; simulated resampling does not guarantee every
rare variant appears in every trial.

## Commands

Use the committed alignment without network access:

```sh
python3 -m viral_pooling.full_benchmark
```

Re-download every source file, verify, normalize and align (requires MAFFT):

```sh
python3 -m viral_pooling.full_public --download
```

Rebuild only the alignment from the committed raw sources:

```sh
python3 -m viral_pooling.full_public
```

Full download provenance is in `provenance.json`. Benchmark results and
limitations are in `results/public_hcv_all/README.md`.
