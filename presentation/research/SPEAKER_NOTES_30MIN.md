# Speaker notes for the 30-minute presentation

36 main slides plus two backup slides. Budget approximately 8 minutes for context/model, 6 for the published algorithm, 8 for our changes, 4 for experiments, and 4 for guarantees/conclusions. Adjust pace during rehearsal.

## Slide 1: Compatibility-Aware Viral Sample Pooling

Introduce the project as an optimization study. We are designing which samples to mix, and evaluating how the resulting design affects our ability to recover sample identities. The public sequences are real, but pooled observations are simulated.

## Slide 2: The question we study

State the central question. Explain the route through the talk: the problem, the published baseline, our three changes, and evidence. Audience members do not need biological expertise.

## Slide 3: Biological context: what is one input sample?

Distinguish a person/sample from a sequence. One specimen may contain multiple viral variants, so 1,586 sequence entries do not mean 1,586 patients. Our experimental unit for pool design is the specimen file.

## Slide 4: Why mix samples before sequencing?

Point to the four source tubes and the three mixtures. Each sample can appear in several pools. We seek fewer preparations, while tracking a unique pattern for every source. These drawings are conceptual.

## Slide 5: How overlapping pools identify specimens

Read the rows as binary codes. A is in pools 1 and 2, B in 1 and 3. Ask the audience which pool distinguishes A from B: pool 2 or pool 3 works. D is present only in pool 3.

## Slide 6: What makes a pooling design valid?

Define capacity in specimen count, not bases or reads. Compatibility applies within each pool. Coverage and unique signatures apply to the complete design. Every constraint is mandatory.

## Slide 7: Why is finding the best design difficult?

Explain the combinatorial explosion without implying exhaustive search is the only possible exact algorithm. Even a good next choice can create poor later choices. NP-hardness motivates approximation analysis and heuristic evaluation.

## Slide 8: The optimization problem

Walk through each mathematical constraint using the previous example. Explain G[P] as the graph induced by the chosen specimens. The last line says exactly one endpoint of every specimen pair appears in some pool.

## Slide 9: Two graphs: allowed mixtures and unresolved identities

Define a vertex as a specimen. In G, an edge permits mixing. In H, an edge means signatures are still identical. G stays fixed; H shrinks after each pool. The illustrative G differs from the assumed complete graph in the main public-data experiment.

## Slide 10: A graph cut simply divides vertices into two sides

Explain cut from scratch. The selected pool is one side, all other specimens the other side. Count AC, AD, BC and BD as four crossing pairs. A and B have the same new bit, so their edge remains.

## Slide 11: Maximum Cut and the extra pooling constraints

Define Maximum Cut as maximizing crossing edges. Show why two on each side gives four edges in K4. Our actual problem adds capacity and clique restrictions. Maximum Cut supplies an initial guess, not a complete pooling solution.

## Slide 12: The published greedy pool-design algorithm

GPDA is the published greedy pool-design algorithm. Read the outer loop in plain language: pick a useful feasible pool, record it, and erase the pairs it distinguishes. PoolSearch names the subroutine explained next. Stop when every pair is separated.

## Slide 13: A complete greedy run on four specimens

Work through the full four-specimen run. After AB and AC, D has code 00. Distinctness holds but coverage fails. A singleton D repairs that. This explains why coverage is a separate final step.

## Slide 14: Local search and tabu memory

A local move toggles one specimen in or out. Tabu is temporary memory rather than a biological concept. Undo/backtracking and temporary restrictions help the search explore alternatives instead of cycling. Our implementation imposes bounds.

## Slide 15: How the published algorithm searches for one pool

The published subroutine is called OCBGRP. Explain f as separated pairs minus a large penalty for incompatible pairs. q counts missing compatibility edges. Both sides of the starting cut are tried. Only feasible recorded cliques can become output pools; oversize ones are trimmed. Distinguish these implementation safeguards from an exact reproduction claim.

## Slide 16: Our changes target the same decision: which pool comes next?

Explain that all three proposals target pool selection while preserving the original feasibility constraints. Structure changes the search method; entropy changes its score; LP considers a candidate collection. These are our project extensions, not three algorithms claimed by the original authors.

## Slide 17: Identical signatures form groups of unresolved specimens

Group equal signatures. Within each group every pair is unresolved; between groups pairs are already distinguished. This partition is the structural observation that avoids treating H as an arbitrary graph.

## Slide 18: Why does selecting $a$ of $s$ specimens separate $a(s-a)$ pairs?

Use the four-vertex drawing to derive a(s-a). Every selected member pairs with every unselected member. With four members the reward sequence is 0,3,4,3,0. Adding a member has decreasing benefit.

## Slide 19: Our first method: exploit groups with identical signatures

Introduce s_j as group size, a_j as selected count, and C as a region in which all specimens can mix. Sum the pair rewards subject to pool capacity. Largest positive marginal allocation solves this local problem exactly when the compatible regions cover all feasible pools.

## Slide 20: Worked example: choosing the next pool

For group sizes four and two, the useful marginal gains are 3,1 and 1. With capacity three, take two from the first group and one from the second. Five of seven unresolved pairs disappear. Two pairs remain.

## Slide 21: Our selection algorithm, step by step

Read the selection procedure. Within each compatible region, start with an empty pool and repeatedly take the best available marginal benefit. Compare the resulting pools across regions. Split the signature groups and repeat. Explain that exact local selection does not imply a globally optimal sequence of choices.

## Slide 22: Information gain rewards balanced identification splits

Explain bits as reduction of identity uncertainty. A 4+4 split of eight candidates is more informative than a 1+7 split. Entropy rewards that balance, subject to capacity and compatibility. It does not model sequencing errors or recovery likelihood.

## Slide 23: Our second method: choose the most informative pool

Present the entropy formula only after intuition. H2 is binary entropy. Multiply by group size and sum. The same decreasing-marginal machinery selects the highest score on our supported graph families. Related Test Cover theory motivates this change, but we do not claim its every theorem automatically transfers.

## Slide 24: The LP model covers identification requirements

Explain the covering matrix. Rows are tasks that must be satisfied; columns are possible pools. A column covers specimen membership rows and separated-pair rows. There are 5,151 requirements for 101 specimens. Fractional variables make an LP, whose solution guides candidate generation.

## Slide 25: Our third method: improve a collection of candidate pools

Explain x_P as a binary decision to use a pool. The objective counts selected pools. Every requirement must be covered at least once. The full candidate family is huge, so our implementation starts from a restricted family.

## Slide 26: LP-guided search: what the implementation actually does

Dual weights act as values for satisfying requirements. Search for a feasible pool worth more than its cost, then add it. Our pricing is heuristic, and the final integer solve has a time limit. Keeping the baseline incumbent ensures the returned design is no worse in pool count than that incumbent. This is not global optimality.

## Slide 27: How we recover the sources of pooled sequences

Walk through the recovery flow. The known design constrains which specimen could have produced observations across pools. PD/GI and kGEM implement deconvolution and sequence clustering in our existing pipeline. Source labels remain with the simulator for scoring; the inference algorithm does not see them. Recovery details are held constant so this study isolates pool-design changes.

## Slide 28: Public HCV data and experimental setup

Describe all 101 files and 1,586 entries. Every method receives exactly the same source multiset for each seed, with 13,840 total observations. Three seeds are resampling runs from one biological cohort, not three independent cohorts.

## Slide 29: Pool-count gains occur at the tightest capacity

Explain axes and the overlapping curves at larger capacities. Entropy saves two of 44 pools only at T=4. All methods tie at the other capacities. The gray lower bound is a mathematical necessary condition, not another design.

## Slide 30: Fewer pools can reduce recovery quality

Explain recall as correctly recovered observations divided by all input observations. Accuracy conditions on predicted entries. Structure has the highest mean recall at 44 pools; entropy has the lowest pool count but lower recall. Avoid declaring an unconditional winner.

## Slide 31: Sensitivity to modeled compatibility restrictions

Explain that metadata seeds create simulated titer restrictions on the same real specimen IDs. These are design-only scenarios. Explicitly point out seed 41, where structure and entropy use more pools. Exact local optimization can still lead to worse global greedy outcomes.

## Slide 32: What is an approximation ratio?

Define OPT as the unknown minimum feasible pool count. A universal approximation ratio quantifies all instances in a class. A lower-bound certificate on one instance is useful but answers a narrower question. An empirical baseline improvement alone proves neither.

## Slide 33: A lower bound from distinct specimen signatures

Count minimum possible signature weights. At m=40 there are 40 weight-one codes. The remaining 61 need at least weight two, totaling 162 memberships. Capacity permits only 160. Hence 40 is impossible. Any smaller feasible design could be padded with an extra nonempty singleton to make 40, so it is impossible as well. Thus OPT is at least 41.

## Slide 34: How close are our designs to the optimum?

Distinguish the conditional harmonic bound for exact greedy pair selection from the original tabu heuristic. H_M is the sum 1+1/2+...+1/M. The extra singleton handles coverage. For this main instance only, 42 divided by OPT is at most 42/41. OPT might be 41 or 42; we did not establish which.

## Slide 35: Implementation and limits of the study

Explain what was implemented and tested, then the major limitations: assumed compatibility, simulated observations, only one cohort, three resampling seeds, and bounded heuristic searches. Do not equate saved test results with clinical validation.

## Slide 36: Conclusions

Restate the measured contribution: exploiting signature structure, changing the score, and using global requirement weights. Pool reduction and recovery improvement diverge. Suggest independent datasets and measured compatibility as the next evaluation.
