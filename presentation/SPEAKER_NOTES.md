# Presenter notes

A roughly 12-minute presentation. All result slides use the new 300-record subset.


## Slide 2: Pooling reduces mixtures but makes identification harder

A person can carry many related HCV variants. In the laboratory, HCV RNA is converted into DNA before the target region is sequenced. Here we use published reconstructed sequences and simulate pooling. We did not handle blood, perform PCR or run a sequencer. Reduced pool count alone does not prove laboratory cost savings. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 3: The chapter uses two graphs at the start

Both graphs have exactly the same vertices: specimens. G stays fixed and encodes allowed mixing. A pool must be a clique of G. H starts complete regardless of G, because every pair must be distinguished even if it is incompatible. GPDA deletes edges only from H. The sparse G shown here is an illustration. Our HCV experiment assumes G is complete because titers and epidemiological restrictions are unavailable. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 4: Viral Sample Pool Design

Formally minimize |P| subject to union of P_i equal to V, 1 <= |P_i| <= T, each induced G[P_i] complete, and for every u != v some i has |P_i intersect {u,v}|=1. Distinguishability is mandatory. It is not a soft objective to satisfy as much as possible. A valid design does not guarantee correct clustering. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 5: GPDA greedily separates unresolved pairs

Four mutually compatible specimens and capacity two form an illustrative example, not biological data. H initially has six edges. Pool {A,B} separates AC, AD, BC, BD, leaving AB and CD. Pool {A,C} separates both remaining pairs. D is uncovered, so add singleton {D}. Final signatures are A=110, B=100, C=010, D=001. Three pools are necessary because two pools give only three nonzero signatures. The displayed pool order illustrates valid greedy choices and does not claim the implementation uses these exact ties. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 6: Tabu search selects each candidate pool

The objective is cut_H(A,V\A) minus M times the number of nonedges of G inside A. The chapter gives the flip gains. Our code treats nonpositive gain as a stop/undo condition, records only feasible cliques, caps search and provides a singleton fallback. GPDA with heuristic tabu selection has no proved end-to-end approximation ratio in our implementation. The one-half guarantee belongs only to the MaxCut initialization. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 7: Sequence recovery uses nested procedures

These are cooperating procedures, not competing algorithms. GPDA calls OCBGRP tabu search during design. During recovery PD calls GI, which calls kGEM. A population might contribute slightly different variants to each pool, so literal string intersections can miss it. GI clusters the union of reads, requests k=W times the union specimen count, and keeps clusters with both origins. Queue differences remove observation IDs. We replace both queue operands, an explicit chapter interpretation. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83. kGEM seeds the most frequent read then farthest-first Hamming seeds, fits mixture weights by EM, updates smoothed consensus alleles, and assigns each read by its posterior. The observation likelihood is a product over aligned positions, computed in log space.


## Slide 8: Exactly 300 public sequence records

Working interpretation of the requested 300-sample limit: exactly 300 sequence records, not 300 patients. Reserve one record per specimen and allocate the remainder proportionally by largest remainders. Uniformly sample records within each specimen using selection seed 300, without inspecting outcome quality. Normalize retained frequency mass, remove gaps, and realign only the selected 300 records using MAFFT 7.526. Janiak et al. (2019), doi:10.1038/s41598-019-49258-y. Dataset: Kamila Caraballo Cortes (2019), doi:10.5281/zenodo.3266795, CC BY 4.0.


## Slide 9: Experimental protocol

The input limit counts source sequence records. Independent resampling can create more observations than source records. Ground-truth source labels are used only for scoring and are withheld from clustering. The 300 records are reconstructed haplotypes, not raw RNA sequencing reads. Frequency renormalization and subset selection change the input distribution. These results replace the older 338-record presentation figures. Janiak et al. (2019), doi:10.1038/s41598-019-49258-y. Dataset: Kamila Caraballo Cortes (2019), doi:10.5281/zenodo.3266795, CC BY 4.0.


## Slide 10: Output-quality metrics

Accuracy and read recall coincide in these runs because all observations receive exactly one assignment. Both metrics can hide poor specimen-specific recall. Specimen 201 has a singleton pool, which makes its recovery trivial. Excluding singleton specimens gives a useful additional metric. Pool ratio 0.50 does not demonstrate 50% monetary savings because sequencing depth and cost are not fixed.


## Slide 11: Mean assignment accuracy is 71.77%

These are newly executed results for the selected 300 records. The mean accuracy is 71.769230769%. Every observation was assigned once. Seed 94 leaves specimen 80 empty after W=4, although its observations are assigned to other specimens. Five seeds resample the same eight specimens and are not independent clinical cohorts. Source: results/public_hcv_300/result.json.


## Slide 12: Recovery varies greatly across specimens

A positive recovered set does not imply a correct specimen assignment. In this run only 8 of the 160 observations from specimen 80 were recovered correctly. The automatic retry checks empty sets, not accuracy, because true labels are unavailable in real use. Specimen 201 requires no deconvolution of a mixed specimen population. Source: results/public_hcv_300/result.json.


## Slide 13: Clustering multiplier W changes recovery

W controls how many clusters GI requests. On this subset W=1 gives 50.10%, W=2 gives 71.44%, and W=3 gives 71.73%. Specimen 80 remains empty even at fixed W=3. The adaptive main experiment reaches W=4 for seed 91 and scores 72.40%. More clusters are not guaranteed to help. This is a sensitivity analysis, not an independent-baseline comparison. Source: results/public_hcv_300/result.json.


## Slide 14: Implementation and chapter fidelity

The code implements GPDA, OCBGRP tabu search, PD/IS, GI and kGEM from the chapter. It is not a verbatim reproduction. kGEM uses epsilon=0.01, squared-frequency tolerance 1e-9, maximum 500 inner and 100 outer iterations, and log-domain probabilities. Tabu uses 10,000 iterations per orientation and bounded tenure retries. The graph equations, feasibility and sample-separation constraints have verification tests. Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.


## Slide 15: Limitations and next steps

Our main conclusion is that fewer feasible pools do not guarantee accurate recovery. VSPD is NP-hard, and the implementation gives heuristic designs without a proved approximation ratio. The biological evidence covers one genotype-1 subset from one study. Source estimates are reconstructed haplotypes. Renormalizing frequencies after subsetting removes some original variant mass. A future study should vary one experimental factor at a time and verify what the professor means by 300 samples.


## Slide 16: References and project files

The chapter is the primary algorithm specification. The public dataset provides reconstructed HCV HVR1 sequences and frequency estimates. The repository includes subset provenance, per-specimen metrics, confusion matrices, and both the presentation source and its LaTeX version. No original copyrighted chapter PDF is distributed.
