# Algorithms comparison without a supplied graph

The main algorithm is a project extension based on Test Cover / Set Cover,
not a reproduction of the chapter's graph heuristic. It accepts specimen IDs,
a capacity T, and optionally an explicit candidate-pool list. It builds no
compatibility graph G or unresolved-pair graph H. By default, it enumerates
all subsets of size 1..T. This deliberately omits biological incompatibilities.
Representing pairs as requirements is mathematically equivalent to cut coverage;
removing the graph data structure does not remove the separation requirement.

## Formulation and guarantee

The requirement universe contains n specimen-presence tokens and n(n-1)/2
pair-separation tokens. A candidate pool covers its members' presence tokens
and the pairs containing exactly one member. Greedy repeatedly selects the
candidate covering the most uncovered tokens, using exact enumeration rather
than tabu search. This is ordinary unweighted greedy Set Cover.

For q = n + n(n-1)/2, the standard charging argument gives at most H_q OPT
pools, with H_q <= 1 + ln(q). Charge each newly covered token 1/g when its
selected pool covers g new tokens. For an optimal pool covering d tokens,
its tokens' total charges are at most H_d: when r of its tokens remain,
greedy's gain is at least r. Sum over an optimal cover to obtain H_q OPT.
The coverage tokens ensure nonzero signatures without a separate repair.

This applies relative to the supplied candidate family. With all subsets of
size at most T it applies to the full unrestricted-mixing model. It does not
apply to a biologically constrained model whose prohibited pools are unknown.
For arbitrary capacity, full enumeration is exponential. With fixed T,
K=sum_{k=1}^T binomial(n,k)=O(n^T). The simple implementation costs O(Kq)
preprocessing, at most q greedy scans of K masks, and stores O(Kq) bits
before Python overhead. It caps K at 200,000 and fails explicitly above that.
Python big-integer mask operations also scale with q's machine-word count.
This is polynomial for fixed T, not a practical scalability claim for large n.
The NP-hardness of general Test Cover or graph-constrained VSPD does not by
itself establish hardness of this symmetric all-subsets special case.

## Measured design results

Eight specimen IDs from the 300-record HCV experiment. Sequence strings and
source-frequency labels do not influence the pool-design objective. Capacity
is the only constraint in the main model. Chapter GPDA receives complete G
only as a comparison under the same permitted-pool family.

| Capacity T | Candidate pools | Graph-free greedy | Chapter GPDA | Certified OPT | Both counts / OPT |
|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 8 | 8 | 8 | 1.00 |
| 2 | 36 | 6 | 6 | 6 | 1.00 |
| 3 | 92 | 5 | 5 | 4 | 1.25 |
| 4 | 162 | 4 | 4 | 4 | 1.00 |

The certificates combine feasible pool lists (saved in result.json) with
m >= ceil(log2(n+1)), m >= ceil(n/T), and m >= ceil(2n/(T+1)). The last bound
holds because at most m nonzero distinct signatures can have weight one;
the total membership count is at least 2n-m and at most mT.

At T=3 a four-pool witness is {0,4,7}, {1,4,5}, {2,5,6}, {3,6,7}.
It has eight distinct nonzero signatures and meets the four-pool information
lower bound. Greedy's five pools demonstrate a real nonoptimal result.
At T=4 both methods find the same unordered pool family, in different order.
The existing 71.77% mean recovery belongs to the original GPDA sampling/order
and is not a new independent graph-free accuracy result. Pool minimization
and downstream recovery accuracy remain separate metrics.

## Relationship to the chapter and further work

Chapter §§3.2.1–3.2.3 use G, H, clique-cut selection and tabu search. The new
method retains coverage, capacity and separation but replaces that optimization
procedure and excludes compatibility constraints. Its Set Cover guarantee is
an extension justified by related literature, not a theorem claimed for GPDA.
A future graph comparison should use measured titers and independently known
epidemiological exclusions. We should not manufacture titers, or treat a
sequence-distance threshold as a clinically validated mixing rule. If using
sequences as a pilot compatibility proxy, disclose that assumption and whether
these sequences would actually be known before sequencing the pools.

## Sources

- Skums et al. (2016), [chapter](https://doi.org/10.1002/9781119272182.ch3), §§3.2.1–3.2.3.
- Skums et al. (2015), [original article](https://doi.org/10.1093/bioinformatics/btu726).
- De Bontridder et al. (2002), [Approximation algorithms for the test cover problem](https://pure.tue.nl/ws/portalfiles/portal/2021610/559540.pdf), §§2–3. The report discusses pair-to-Set-Cover reduction and a stronger specialized bounded-test algorithm. We implement the basic greedy reduction with added coverage tokens, not their two-phase O(log T) algorithm.
- Public biological sequences: [Janiak et al. (2019)](https://doi.org/10.1038/s41598-019-49258-y), [Zenodo](https://doi.org/10.5281/zenodo.3266795), CC BY 4.0.

Run `python3 -m viral_pooling.design_comparison` and
`python3 -m unittest discover -s tests -v` from the repository root.
