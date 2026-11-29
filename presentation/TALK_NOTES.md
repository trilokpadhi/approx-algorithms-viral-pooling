# Algorithms-focused presentation notes

Target speaking time: **12 min 10 sec** for 14 main slides. Three backup slides follow.
For a 10-minute slot, shorten the biological context, complexity discussion and proof explanation.

## 1. Title and participants (20 seconds)

We study how to choose a small collection of overlapping pools. This talk focuses on a graph-free Test Cover extension with a proved bound, and compares it with the chapter heuristic. We retain the original chapter implementation separately.

## 2. Motivation: fewer pools, identifiable specimens (40 seconds)

A signature is a row of zeros and ones indicating which pools contain that specimen. Distinguishability is compulsory, not something we merely maximize. Biology motivates the design problem. We do not perform laboratory sequencing.

## 3. Our model: capacity-constrained Test Cover (55 seconds)

Capacity counts specimens per pool. The primary method takes no initial graph and uses all subsets of size at most T. This is mathematically equivalent to permitting complete compatibility in the chapter, but no graph is constructed. General Test Cover is NP-hard. That alone does not prove hardness of this symmetric all-subsets special case.

## 4. Reduction to Set Cover (60 seconds)

This is the key course connection. Related Test Cover literature reduces separated pairs to Set Cover. We add specimen-coverage tokens to enforce nonzero signatures directly. Candidate pools are sets, not graph vertices or inferred biological clusters. Source: De Bontridder et al. (2002), section 2; chapter section 3.2.1.

## 5. Greedy chooses the largest remaining gain (55 seconds)

We use deterministic ties: smaller pools first, then specimen-ID order. The implementation uses integer masks to represent token sets. Unlike chapter GPDA, which uses tabu search to choose a clique cut, this version scans every candidate and finds the true maximum remaining gain. It includes presence and separation in the same objective.

## 6. Small example: four specimens, capacity two (65 seconds)

Initially the gains are six for any two-specimen pool. AB covers A and B and separates AC, AD, BC, BD. AC then covers C and separates AB and CD. Finally singleton D supplies its missing coverage. Two pools provide only three nonzero binary signatures, so three pools are optimal. This example follows the new Set Cover implementation, not a new biological dataset.

## 7. Approximation guarantee and proof idea (75 seconds)

Each greedy iteration costs one and its new-token charges sum to one. For each optimal pool, order its tokens by coverage time. The remaining-token inequality yields harmonic charges, including ties covered together. The optimal pools cover U, so adding their charge bounds covers every token at least once. This is the standard Set Cover charging proof, adapted to our presence-plus-separation universe. We do not claim this bound for chapter tabu GPDA.

## 8. Lower bounds let us measure solution quality (55 seconds)

The third argument counts total memberships. There can be no more than m specimens appearing in exactly one pool because their single-one signatures must differ. The other specimens need at least two memberships. Combining that with capacity proves the bound. These are our elementary certificates, separate from the generic approximation theorem.

## 9. Enumeration is exact but limits scalability (40 seconds)

The straightforward implementation constructs K masks over q tokens, then takes at most q greedy steps. Mask operations have a cost depending on the number of machine words in q. We cannot call this scalable simply because eight specimens are fast. The guarantee is polynomial in the explicit candidate list and polynomial in n for fixed capacity.

## 10. Public data and the unit of sample size (45 seconds)

A patient can contribute many viral variants. We must not turn 300 variants into 300 graph vertices and then call them 300 patients. We use public reconstructed haplotypes, not original CDC data. The source subset is deterministic rather than representative. The chapter used 155 specimens for simulation and seven specimens in a laboratory validation.

## 11. Measured pool counts versus certified optimum (60 seconds)

These are actual executed design results. Each OPT value has a feasible witness and a matching lower bound. The ratio here is measured on this instance, not a worst-case theorem. One-pool-per-specimen uses eight pools. At T=4 we reduce that count by half, but this is not proof of a fifty-percent monetary cost saving. The results file saves incidence counts as a secondary metric.

## 12. A concrete case where greedy is nonoptimal (55 seconds)

This is the central approximation example: a concrete failure to reach optimum even with exact greedy gain. These pools are a verification certificate, not an optimizer that our greedy algorithm discovers. The graph method also returns five here. Names A to H correspond to internal IDs zero to seven.

## 13. What follows the chapter, and what changes (60 seconds)

The chapter itself describes GPDA as heuristic. Its internal MaxCut guarantee does not transfer to the final number of pools after tabu search, clique constraints and trimming. We do not copy a prebuilt initial compatibility graph into the main method. Graph-free here describes inputs and representation, not mathematical independence from cut-cover formulations. The models are equivalent when all pairs are allowed.

## 14. Conclusions and limitations (45 seconds)

We should confirm the professor accepts the unrestricted-mixing model rather than treating their comment as a fully specified requirement. Real titers and epidemiological exclusions would justify compatibility restrictions. Sequence-distance rules could be exploratory proxies only, with disclosure of data availability and possible pre-sequencing information leakage. We have no claim that graph-free is biologically superior. Stop here for the main talk.
