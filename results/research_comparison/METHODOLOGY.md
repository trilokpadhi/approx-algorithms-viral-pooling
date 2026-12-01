# Refining the chapter's pool-selection step

## Source specification and baseline

Primary specification: Skums et al., *Pooling Strategy for Massive Viral
Sequencing*, chapter 3, §§3.2.1–3.2.3 and §3.3,
[DOI](https://doi.org/10.1002/9781119272182.ch3). Related original article:
[Skums et al., Bioinformatics 31(5), 682–690](https://doi.org/10.1093/bioinformatics/btu726).

The baseline is our existing executable GPDA/OCBGRP implementation, not the
original authors' executable and not a claim of verbatim reproduction. It
retains G, the unresolved-pair graph H, the clique-cut objective, both MaxCut
orientations, tabu/undo search, capacity trimming and coverage repair. Previously
documented interpretations include handling nonpositive gains, recording only
feasible clique states, cycle detection, bounded retries/iterations and a positive
singleton fallback. Full comparison uses its unchanged default parameters.
The chapter's kGEM/PD/GI implementation is unchanged across recovery methods.

No multi-agent system is used. The earlier graph-free Test Cover method is not
part of this comparison. Rejected engineering prototypes are not part of this
experiment or its published modules.

## How the compatibility graph is designed

G has one vertex per specimen-file ID. Edge uv means the two specimens are
allowed to share a pool. A pool must be a clique, and must contain at most T
specimens. G is distinct from H, whose edges mean specimen pairs not yet
separated by selected pool memberships.

The chapter does not prescribe one universal graph or provide a graph for this
later public dataset. It models mixing restrictions from viral titers and
potential epidemiological relationships. Its §3.4.1 titer simulation draws
integer values in 1..20 and uses an edge when their difference is at most 4.

The public HCV deposit contains sequence records and within-specimen variant
frequencies, not a measured compatibility graph or a per-specimen titer map.
Variant frequencies are not viral titers. The associated study's Table 1 reports
cohort-level viral-load statistics, which cannot be assigned to individual FASTA
IDs. We do not invent that mapping.

Main experiment: all 101 specimen files, with G assumed complete. Every pair
is allowed, so G provides no exclusion pruning. This is a modeling assumption,
not a clinical mixing recommendation.

Sensitivity scenarios: reuse all 101 specimen IDs but generate simulated titer
metadata with fixed seeds 31, 37 and 41, integer range 1..20 and threshold 4.
These are chapter-style synthetic compatibility models, not measured biological
compatibility and not synthetic viral sequences. All four methods receive the
same G and T within a case. The generated values and edges are saved.

Using G can eliminate infeasible candidates and its special structure can make
search much faster. Arbitrary G still requires a hard clique-constrained search;
adding restrictions does not automatically make optimization easier. Our
structural solver specifically exploits complete or titer-threshold graphs.

## 1. Structure-aware GPDA

Related graph fact: interval graphs have only linearly many maximal cliques.
See Bläsius and Rutter, *Simultaneous PQ-Ordering with Applications to Constrained
Embedding Problems*, [paper](https://hpi.de/friedrich/docs/publications/2016/TALG_b.pdf),
§4.2 / Theorem 4.4, for interval-graph clique structure. We use this structural
fact, not their full algorithm. A threshold rule |t_u-t_v|<=R gives a unit interval
graph. Its maximal cliques can be obtained from sorted threshold windows.

Our derived observation: H is a disjoint union of cliques corresponding to
specimens with identical current signatures. A selected pool splits each such
ambiguity class. For a class of size s, selecting a specimens separates a(s-a)
pairs. Within a compatible region C, choose 0<=a<=|C intersect class|, with
sum(a)<=T. The objective is separable and discretely concave: marginal gains
s-2a-1 decrease. Repeatedly take the largest positive available marginal gain.
This solves the next-pool problem exactly within C. Taking the best result over
a complete maximal-clique family solves the next-pool problem exactly for G.

This does not enumerate every subset of C. For complete G there is one region;
for threshold G there are at most n maximal windows. For arbitrary G the family
may be exponential, so no polynomial-time general-graph claim is made.
The code requires a supplied complete region family. It verifies clique validity
and vertex coverage; exhaustive tests verify full feasible-clique coverage for
small threshold graphs. Missing compatible regions would invalidate exactness.

The outer loop remains greedy pair separation with at most one singleton for
coverage, matching the chapter's separation-first objective. Exact next-pool
selection is not an exact globally optimal design. The ordinary greedy-cover
analysis gives the conditional bound m<=H_M OPT_sep+1<=H_M OPT_VSPD+1,
M=binomial(n,2), for n>=2, on these structured families. This is an adaptation of
standard covering analysis, not a new claimed result for arbitrary graphs or
for the chapter's tabu heuristic. The individual examples' exact OPT values
are not known here.

## 2. Information-gain GPDA

Related work: Caianiello and Sabetta, *Entropy-based Improved Approximation for
Test Cover*, [technical report](https://people.disim.univaq.it/~pasquale.caianiello/TR/EntropyTestCover.pdf),
MIC algorithm and Theorem 3.9. It selects tests by conditional entropy and
analyzes an exact-selection test-cover algorithm. The report cover says TRCS
001/2013 and the article title page bears an earlier date; cite its title and
report identifier rather than treating these as separate experiments.

Our adaptation preserves the same G, capacity, ambiguity groups and coverage
repair. It replaces raw pair reward by sum_j s_j H_2(a_j/s_j), the conditional
entropy gain up to a common normalization by n. Inside each compatible region,
this is also separable concave, so the marginal allocation routine selects the
maximum-entropy pool exactly. It does not run unconstrained entropy search and
then ignore compatibility. It also does not optimize recovery likelihood.

The source's guarantee assumes its exact test-selection model; it is not the
chapter's guarantee. Our separation-first variant adds coverage repair, and
its efficient exact oracle is limited to the structured families above. We
report observed pool counts and explicit lower bounds, not a claimed new
constant-factor guarantee or an arbitrary-graph entropy guarantee.

## 3. LP-guided compatible pool generation

Related work: Lübbecke and Desrosiers (2005), *Selected Topics in Column
Generation*, [paper](https://or.rwth-aachen.de/files/research/publications/cgsurvey.pdf),
DOI 10.1287/opre.1050.0234. We adapt restricted-master LP and pricing principles,
not a published viral-pooling implementation from that survey.

Define coverage requirements for each specimen and separation requirements
for each pair. Each variable represents a feasible pool. The full integer
model minimizes the sum of selected pools subject to each requirement being
covered. Start the restricted master with chapter GPDA pools and all singletons.
Solve its LP relaxation. Dual weights price a candidate pool by the total
weight of its covered requirements. A compatible pool priced above one can
have negative reduced cost and is added to the master.

Pricing is heuristic feasible add/remove/swap search, with four starts and at
most 50 improving moves per start. It retains G and capacity throughout.
At most 30 column-generation rounds add pools. Then solve the integer covering
model over generated columns, with a 10-second limit. Retain the better of its
validated incumbent and the original chapter design. This refinement uses
restricted integer selection rather than claiming that naive fractional
rounding will necessarily improve on GPDA. It is not branch-and-price.

The restricted LP is not a valid lower bound on full VSPD by itself. Restricted
integer optimality is not full VSPD optimality. No global approximation ratio
is asserted for heuristic pricing plus time-limited restricted selection.
Time includes construction of the baseline used as its initial solution.
It has more compute resources than the other methods; this is a quality/runtime
tradeoff experiment, not an equal-time comparison.

We additionally return a conservative valid full-family dual lower bound.
For nonnegative dual values y, set d_v=y_v+sum_u y_uv. Any pool P has covered
dual weight <=sum_{v in P}d_v, so U=sum of the largest T values d_v is an upper
bound on all capacity-feasible pool prices, ignoring G. Dividing y by max(1,U)
makes it feasible for the full dual. Sum(y)/max(1,U) is therefore a full-family
lower bound. This calculation uses exact rational representations of the
floating-point dual values, and does not rely on failed heuristic pricing as
a certificate. The bound can be weak, and is reported separately from stronger
combinatorial bounds. Restricted-master dual weights are not treated as proven
full-family prices without this scaling.

## Other quality certificates

A design with m pools needs n distinct nonzero binary signatures and at most
mT total memberships. Fill the n lowest-weight nonzero m-bit strings. If even
those require more than mT memberships, m pools are impossible. Searching m
for the first value passing this test gives the saved signature-weight lower
bound. It ignores G and is valid for all graphs. Passing the test does not
construct a design or prove feasibility. Report m/LB as a certified upper
bound on that instance's ratio to OPT, not the actual m/OPT or a universal
approximation factor.

## Dataset, recovery and fair comparison

Use all 101 specimen files and 1,586 sequence entries, aligned to 221 positions.
See data/public_hcv_all/README.md for source provenance, licensing, genotype
composition and the two headerless-file exceptions. No source labels or sequence
strings influence the pool-design choices. All output designs are validated.

Run recovery only on the main complete-graph case at T=4, seeds 91–93. Every
method receives exactly 13,840 observations and identical numbers per specimen
(137 or 138), distributed evenly across that specimen's pool appearances.
Use common per-specimen random streams, and canonical lexicographic pool order.
Source sequence multisets are hashed and checked to match across methods.
This controls input observations and total sequencing budget while changing
pool design. Recovery still uses anonymous observation IDs and known pool
memberships, with truth labels withheld until scoring. PD/GI/kGEM uses W=2,
retrying through 4 on empty specimens, unchanged for every method.

This matched-budget protocol differs from the earlier fixed-80-observations-per-
membership experiment. Its baseline must be rerun; do not compare new accuracy
against the old 95.07% as if the protocol were unchanged. More or fewer specimen
appearances change how observations are distributed among pools. These are
simulated mixtures of real reconstructed variants, not wet-lab validation.
The three seeds share one biological cohort and do not prove generalization.

Primary metric is valid final pool count. Also report runtime, memberships,
assigned-entry accuracy, input recall, macro recall, empty specimen counts and
unassigned observations. Fewer pools do not establish monetary savings or
better recovery. Titer-model results are design-only sensitivity checks; they
must not be presented as measured HCV titer experiments.
