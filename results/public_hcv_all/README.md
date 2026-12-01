# Full public HCV experiment

All 101 source specimen files and all 1,586 sequence entries are included. The input has 1,544 distinct aligned strings, 221 alignment columns and ungapped sequence lengths of 167–179 bases. Source: [Caraballo Cortes (2019), Zenodo](https://doi.org/10.5281/zenodo.3266795), CC BY 4.0; [Janiak et al. (2019)](https://doi.org/10.1038/s41598-019-49258-y).

## Pool design

This uses the existing chapter GPDA/tabu implementation, not the graph-free Set Cover extension or the proposed LP/entropy/structure-aware methods. Every source specimen-file ID is a design vertex. Compatibility is assumed complete because the deposit does not supply sufficient specimen-level titer/epidemiological metadata for the chapter's mixing restrictions. This is a modeling assumption, not a biological recommendation.

| Capacity T | GPDA pools | Memberships | Basic lower bound | Design time (s) |
|---:|---:|---:|---:|---:|
| 4 | 44 | 173 | 41 | 25.736 |
| 15 | 16 | 226 | 13 | 9.102 |
| 25 | 12 | 276 | 8 | 5.417 |
| 35 | 10 | 316 | 7 | 3.262 |

All designs pass coverage, capacity, clique feasibility and distinct nonzero-signature checks. The lower bound is max(ceil(log2(n+1)), ceil(n/T), ceil(2n/(T+1))). These bounds do not certify the optimum here. A count divided by this bound is an upper bound on the instance's ratio to OPT, not a measured exact ratio or a universal approximation guarantee. Runtime is one local wall-clock measurement and depends on hardware and load.

## Recovery experiment

Capacity T=4; 44 fixed pools and 173 specimen-pool memberships. Each trial samples 80 observations per included specimen per pool, giving **13,840 observations**. Use seeds 91–95. PD/GI/kGEM starts at W=2, retries through W=4 only when a recovered specimen is empty, and otherwise retains the existing chapter-based implementation. The same pool design is reused across seeds. Source labels are available to scoring only.

| Seed | Correct observations | Assigned-entry accuracy | Input-observation recall | Unassigned | Empty specimens | Final W |
|---:|---:|---:|---:|---:|---:|---:|
| 91 | 12997/13840 | 94.76% | 93.91% | 124 | 2 | 4 |
| 92 | 13184/13840 | 95.93% | 95.26% | 96 | 0 | 3 |
| 93 | 13088/13840 | 94.90% | 94.57% | 49 | 1 | 4 |
| 94 | 12935/13840 | 93.85% | 93.46% | 57 | 1 | 4 |
| 95 | 13235/13840 | 95.93% | 95.63% | 43 | 1 | 4 |

Mean assigned-entry accuracy: **95.07%**. Mean recall over all input observations: **94.57%**. Mean macro specimen recall: **94.78%**. Mean unassigned observations: 73.8. No observation has duplicate predicted specimen assignments. All recorded inner and outer clustering fits report convergence. Mean deconvolution time is 20.36 seconds per trial, excluding pool design.

Accuracy = correct assignment entries / all assignment entries. Recall = correctly recovered observations / all input observations. They differ because some observations are unassigned. Empty specimen sets remain failures even when overall accuracy is high.

## Comparison with the earlier experiment

| Measure | Earlier subset | Full deposit |
|---|---:|---:|
| Specimen files | 8 | 101 |
| Sequence entries | 300 | 1,586 |
| Alignment columns | 180 | 221 |
| Pools at T=4 | 4 | 44 |
| Mean assigned-entry accuracy | 71.77% | 95.07% |
| Mean input-observation recall | 71.77% | 94.57% |

This comparison changes the cohort, genotype composition, alignment, design and observation budget. It is **not evidence of an algorithm improvement**. Both use the same underlying chapter-based implementation. Five resampling seeds do not constitute five independent biological cohorts.

## Limitations

- Source variants are error-corrected reconstructed sequences, not raw experimental pooled reads. Mixing and resampling are simulated.
- All source entries are retained. Two headerless specimens and one alternate frequency format require documented normalization; see data/public_hcv_all/README.md.
- Complete compatibility omits titer and epidemiological restrictions. No titers are invented.
- Pool-design optimization uses specimen IDs, not sequence strings. Pool count alone does not establish laboratory cost savings.
- Genotypes 1 and 3 are both included. Some specimens share identical strings, limiting source identification from sequence alone.
- Recovery was run at T=4 only; design counts at larger capacities do not establish recovery quality at those capacities.
- No exact global optimum or new approximation guarantee is claimed. The proposed research extensions are not evaluated in this experiment.
- Earlier reports and presentations describe the older subset and are not silently relabeled as full-cohort experiments.

## Reproduce

```sh
python3 -m viral_pooling.full_benchmark
python3 -m unittest discover -s tests -v
```

Use `--seeds 91` for a single trial, or `--output <directory>` to save an independent run. Without a saved design file, the command constructs and validates all four capacity settings before recovery. With one present it reuses the saved deterministic design; saved runtime values describe its original construction. Raw sources and preprocessing are described in data/public_hcv_all/README.md.

Verification: **29 tests passed** on an isolated export of the files staged for publication (1.410 seconds). Checks include all 101 raw-file checksums, preservation of every sequence entry, explicit source-format handling, all four full-size designs, and unchanged trial results when reusing a saved design.
