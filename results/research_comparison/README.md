# Full-cohort comparison of compatibility-aware GPDA extensions

**All 101 specimen files and all 1,586 source sequence entries are used.** The sequences align to 221 positions. The main compatibility graph is assumed complete. Additional graph scenarios use explicitly simulated titer metadata.

The comparison uses our documented chapter-based GPDA/OCBGRP reproduction, not the authors' original executable. See [methodology, exact differences and related work](METHODOLOGY.md). The three extensions retain clique compatibility, capacity, coverage and distinct signatures. No graph-free replacement is used.

## Main pool-design results

| Capacity T | Chapter baseline | Structure-aware | Information gain | LP-guided | Signature lower bound |
|---:|---:|---:|---:|---:|---:|
| 4 | 44 | 44 | 42 | 43 | 41 |
| 15 | 16 | 16 | 16 | 16 | 14 |
| 25 | 12 | 12 | 12 | 12 | 10 |
| 35 | 10 | 10 | 10 | 10 | 8 |

At T=4, information gain reduces pools from 44 to 42 (**4.55%**), and LP-guided design reduces them to 43 (**2.27%**). Structure-aware selection ties the pool count. At the three larger capacities no method reduces final count. These are one deterministic full-cohort design per capacity, not repeated clinical trials.

| Method, T=4 | Memberships | Design time (s) |
|---|---:|---:|
| Chapter baseline | 173 | 27.1344 |
| Structure-aware | 172 | 0.0044 |
| Information gain | 164 | 0.0035 |
| LP-guided | 172 | 40.3228 |

Times are single-run local wall-clock measurements. Graph/region construction is outside these design timers. Structural methods exploit complete/titer-threshold compatibility and ambiguity-class concavity; arbitrary-graph runtime claims do not follow. LP-guided runtime includes its baseline construction and a time-limited restricted integer solve. It deliberately uses more search work. No equal-time superiority or precise portable speedup is claimed.

## Matched-budget recovery, T=4

Run seeds 91–93 with exactly **13,840 observations per method per seed**. Each specimen has 137 or 138 observations, distributed evenly among its pool appearances. The source sequence multiset is identical across methods for each seed, verified by saved hashes. Canonicalize pool order and keep the same PD/GI/kGEM implementation and W=2..4 policy. Ground-truth specimen labels are used only by the simulator/scoring.

| Method | Pools | Mean assigned-entry accuracy | Mean input recall | Mean macro recall | Mean unassigned | Empty specimens per seed |
|---|---:|---:|---:|---:|---:|---|
| Chapter baseline | 44 | 95.37% | 95.09% | 95.09% | 41.3 | 2, 1, 1 |
| Structure-aware | 44 | 96.84% | 96.29% | 96.29% | 78.0 | 2, 1, 1 |
| Information gain | 42 | 94.21% | 93.65% | 93.65% | 81.7 | 2, 3, 2 |
| LP-guided | 43 | 95.06% | 94.00% | 94.00% | 154.7 | 2, 1, 0 |

Assigned-entry accuracy = correct predicted entries / all predicted entries. Input recall = correctly recovered observations / all input observations. Unassigned observations explain the difference. Macro recall weights specimens equally.

| Method | Seed | Accuracy | Recall | Unassigned | Empty specimens | Final W |
|---|---:|---:|---:|---:|---:|---:|
| Chapter baseline | 91 | 96.01% | 95.77% | 35 | 2 | 4 |
| Chapter baseline | 92 | 95.03% | 94.65% | 55 | 1 | 4 |
| Chapter baseline | 93 | 95.07% | 94.84% | 34 | 1 | 4 |
| Structure-aware | 91 | 96.84% | 96.15% | 99 | 2 | 4 |
| Structure-aware | 92 | 96.86% | 96.16% | 101 | 1 | 4 |
| Structure-aware | 93 | 96.81% | 96.58% | 34 | 1 | 4 |
| Information gain | 91 | 94.32% | 93.79% | 79 | 2 | 4 |
| Information gain | 92 | 94.25% | 93.64% | 89 | 3 | 4 |
| Information gain | 93 | 94.06% | 93.53% | 77 | 2 | 4 |
| LP-guided | 91 | 93.95% | 92.90% | 155 | 2 | 4 |
| LP-guided | 92 | 94.80% | 93.89% | 132 | 1 | 4 |
| LP-guided | 93 | 96.44% | 95.20% | 177 | 0 | 4 |

**Interpretation:** fewer pools and better recovery are different outcomes. Information gain is best on the main pool-count objective, but its recovery must be judged separately from that reduction. Compare all recovery rows before choosing an operational preference. The underlying biological cohort is fixed, and there are only three resampling replicates. Results do not prove generalization to other patients or laboratory protocols.

This matched-budget baseline is newly run. The earlier 95.07% accuracy used 80 observations per specimen-pool membership and a different observation allocation/order; it is not the baseline for this comparison. Source alignment and cohort are unchanged here. All methods see identical input source multisets in the new experiment.

## Chapter-style titer-model sensitivity

These use the same 101 specimen IDs but **simulated**, not measured, titer values in 1..20 with compatibility threshold 4 and fixed seeds 31, 37, 41. They evaluate design only, not biological mixing safety or recovery.

| Metadata seed | Chapter | Structure-aware | Information gain | LP-guided |
|---:|---:|---:|---:|---:|
| 31 | 24 | 22 | 22 | 23 |
| 37 | 22 | 21 | 20 | 22 |
| 41 | 22 | 23 | 23 | 22 |

Both structural methods beat the baseline in two scenarios and lose in one. LP-guided improves one scenario and ties two, retaining its baseline incumbent by construction. There is no universal winner. Do not compare a constrained-graph count directly with the complete-graph count as if they were the same optimization instance.

## Approximation and optimality claims

- The original chapter heuristic has no end-to-end approximation ratio established here. Its MaxCut initialization's 1/2 factor is not a final-pool-count guarantee.
- The structure-aware method solves the next-pool subproblem exactly on the supplied complete/threshold clique families, verified against exhaustive small cases. It does not solve the global design exactly. A standard conditional greedy-cover bound is discussed in METHODOLOGY.md.
- Information-gain literature analyzes exact-selection Test Cover; our structured implementation has an exact score oracle under its stated region assumptions. We do not claim a new general-graph constant approximation ratio.
- LP-guided selection uses heuristic pricing and a time-limited restricted integer solve. Its restricted LP objective is not a full-family lower bound. Exact-rational scaled dual bounds are saved separately, and can be much weaker than the signature bound. No full-family LP optimum is claimed.
- The signature-weight lower bound is 41 at T=4. Therefore 42 pools are **at most 42/41 = 1.0244 times OPT on this modeled instance**. This is a certified instance-specific upper bound, not the measured exact ratio or a universal approximation guarantee.

## Compatibility graph: what is known

G is an input representing allowed mixtures. The chapter constructs/tests compatibility models from titer differences and epidemiological exclusions; it does not provide a universal graph for later datasets. The public FASTA deposit has no specimen-linked titer map or compatibility graph. Cohort viral-load summaries cannot populate per-specimen edges. Variant-frequency percentages are not viral titers. We assume complete compatibility for the main experiment and clearly label generated metadata in additional scenarios. Every method retains G throughout its search/selection.

## Reproduce

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -e '.[research]'
.venv/bin/python -m viral_pooling.research_benchmark
.venv/bin/python -m viral_pooling.research_recovery
.venv/bin/python -m viral_pooling.research_report
.venv/bin/python -m unittest discover -s tests -v
```

LP research requires SciPy. The original chapter pipeline remains usable without this optional dependency. Saved protocol metadata includes interpreter/SciPy versions, parameters and the alignment hash. Integer-solver time limits and local load can affect LP incumbents. Full JSON contains designs, traces, per-specimen metrics, confusion matrices and source-multiset hashes.

Limitations: assumed main compatibility, reconstructed source haplotypes rather than experimental pools, simulated observations without new sequencing errors, small number of resampling seeds, ID/order-dependent design tie breaks, and no actual laboratory cost measurement. Earlier reports and slides are historical and should not be silently relabeled with these results.

Verification: **37 tests passed** in the publication snapshot, including exhaustive small-instance oracle comparisons, full-design validation, weighted-pricing checks, exact-rational dual feasibility and matched-budget/source-multiset checks. See verification.txt.
