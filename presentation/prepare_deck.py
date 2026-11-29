"""Generate editable slide content and a Beamer source from verified results."""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
r = json.loads((ROOT / 'results/public_hcv_300/result.json').read_text())
m = json.loads((ROOT / 'data/public_hcv_300/samples.json').read_text())
source = 'Skums et al. (2016), Pooling Strategy for Massive Viral Sequencing, chapter 3, pp.57–83.'
data_source = 'Janiak et al. (2019), doi:10.1038/s41598-019-49258-y. Dataset: Kamila Caraballo Cortes (2019), doi:10.5281/zenodo.3266795, CC BY 4.0.'
slides = []
def add(title, kind='text', **kw):
    slides.append(dict(title=title, kind=kind, **kw))
add('Pooling reduces mixtures but makes identification harder', body=[
    'A specimen is material from one person. A pool mixes portions of several specimens.',
    'Sequencing produces genetic strings. Each pooled observation needs a source label.',
    'Our goal is fewer valid pools while keeping every specimen distinguishable.'],
    note='A person can carry many related HCV variants. In the laboratory, HCV RNA is converted into DNA before the target region is sequenced. Here we use published reconstructed sequences and simulate pooling. We did not handle blood, perform PCR or run a sequencer. Reduced pool count alone does not prove laboratory cost savings. '+source)
add('The chapter uses two graphs at the start', kind='graphs',
    body=['G: an edge means two specimens may share a pool.', 'H: an edge means the pair has not yet been distinguished.'],
    note='Both graphs have exactly the same vertices: specimens. G stays fixed and encodes allowed mixing. A pool must be a clique of G. H starts complete regardless of G, because every pair must be distinguished even if it is incompatible. GPDA deletes edges only from H. The sparse G shown here is an illustration. Our HCV experiment assumes G is complete because titers and epidemiological restrictions are unavailable. '+source)
add('Viral Sample Pool Design', body=[
    'Input: compatibility graph G=(V,E), n specimens, capacity T.',
    'Objective: minimize the number of pools m.',
    'Every specimen appears in a pool. Every pool is a clique of G with size at most T.',
    'Every pair has different membership signatures: some pool contains exactly one member.'],
    note='Formally minimize |P| subject to union of P_i equal to V, 1 <= |P_i| <= T, each induced G[P_i] complete, and for every u != v some i has |P_i intersect {u,v}|=1. Distinguishability is mandatory. It is not a soft objective to satisfy as much as possible. A valid design does not guarantee correct clustering. '+source)
add('GPDA greedily separates unresolved pairs', kind='greedy',
    note='Four mutually compatible specimens and capacity two form an illustrative example, not biological data. H initially has six edges. Pool {A,B} separates AC, AD, BC, BD, leaving AB and CD. Pool {A,C} separates both remaining pairs. D is uncovered, so add singleton {D}. Final signatures are A=110, B=100, C=010, D=001. Three pools are necessary because two pools give only three nonzero signatures. The displayed pool order illustrates valid greedy choices and does not claim the implementation uses these exact ties. '+source)
add('Tabu search selects each candidate pool', body=[
    'Score a candidate by the number of unresolved pairs it separates.',
    'Penalize incompatible pairs inside the candidate by M=|E(H)|+1 each.',
    'Start from a half-approximate MaxCut and examine both orientations.',
    'Use improving vertex moves, undo operations and temporary forbidden moves. Trim to capacity T.'],
    note='The objective is cut_H(A,V\\A) minus M times the number of nonedges of G inside A. The chapter gives the flip gains. Our code treats nonpositive gain as a stop/undo condition, records only feasible cliques, caps search and provides a singleton fallback. GPDA with heuristic tabu selection has no proved end-to-end approximation ratio in our implementation. The one-half guarantee belongs only to the MaxCut initialization. '+source)
add('Sequence recovery uses nested procedures', kind='pipeline',
    body=['PD manages the pool-refinement queue.', 'GI keeps clusters represented in both pools.', 'kGEM clusters aligned reads using a likelihood model.'],
    note='These are cooperating procedures, not competing algorithms. GPDA calls OCBGRP tabu search during design. During recovery PD calls GI, which calls kGEM. A population might contribute slightly different variants to each pool, so literal string intersections can miss it. GI clusters the union of reads, requests k=W times the union specimen count, and keeps clusters with both origins. Queue differences remove observation IDs. We replace both queue operands, an explicit chapter interpretation. '+source)
add('Exactly 300 public sequence records', kind='table',
    headers=['Specimen ID','Selected records','Original records'],
    rows=[[a['source_sample'],str(a['selected_count']),str(a['source_count'])] for a in m['selection_audit']],
    footer='300 records from 8 specimens. The professor’s intended meaning of “samples” needs confirmation.',
    note='Working interpretation of the requested 300-sample limit: exactly 300 sequence records, not 300 patients. Reserve one record per specimen and allocate the remainder proportionally by largest remainders. Uniformly sample records within each specimen using selection seed 300, without inspecting outcome quality. Normalize retained frequency mass, remove gaps, and realign only the selected 300 records using MAFFT 7.526. '+data_source)
add('Experimental protocol', body=[
    'Input: 300 haplotype records, 296 distinct aligned strings, 180 columns.',
    'Assume all pairs compatible. Set T=4. GPDA produces 4 pools for 8 specimens.',
    'Draw 80 observations per included specimen per pool: 1,040 simulated observations per run.',
    'Run seeds 91–95. Start W=2 and retry through W=4 only if a specimen is empty.'],
    footer='Real public HCV sequences. Computationally simulated mixtures and sampling.',
    note='The input limit counts source sequence records. Independent resampling can create more observations than source records. Ground-truth source labels are used only for scoring and are withheld from clustering. The 300 records are reconstructed haplotypes, not raw RNA sequencing reads. Frequency renormalization and subset selection change the input distribution. These results replace the older 338-record presentation figures. '+data_source)
add('Output-quality metrics', body=[
    'Pool-to-specimen ratio: m/n. Here, 4/8=0.50.',
    'Assignment accuracy: correct predicted entries / all predicted entries.',
    'Read recall: observations assigned to their true specimen / all observations.',
    'Macro recall averages specimen recalls equally. Also report recall excluding the singleton specimen.'],
    footer='Track empty specimens, unassigned reads, duplicate assignments and clustering convergence.',
    note='Accuracy and read recall coincide in these runs because all observations receive exactly one assignment. Both metrics can hide poor specimen-specific recall. Specimen 201 has a singleton pool, which makes its recovery trivial. Excluding singleton specimens gives a useful additional metric. Pool ratio 0.50 does not demonstrate 50% monetary savings because sequencing depth and cost are not fixed.')
add('Mean assignment accuracy is 71.77%', kind='table',
    headers=['Seed','Correct / total','Accuracy','Final W'],
    rows=[[str(t['seed']),f"{t['correct_assignments']}/1040",f"{100*t['accuracy']:.2f}%",str(t['deconvolution']['w'])] for t in r['trials']],
    footer='Range 70.77–73.17%. Macro recall 72.77%. Recall excluding singleton specimen 69.42%.',
    note='These are newly executed results for the selected 300 records. The mean accuracy is 71.769230769%. Every observation was assigned once. Seed 94 leaves specimen 80 empty after W=4, although its observations are assigned to other specimens. Five seeds resample the same eight specimens and are not independent clinical cohorts. Source: results/public_hcv_300/result.json.')
add('Recovery varies greatly across specimens', kind='table',
    headers=['Specimen','Correct / true observations','Recall'],
    rows=[[s['source_sample'],f"{s['correct']}/{s['true_observations']}",f"{100*s['recall']:.2f}%"] for s in r['trials'][0]['per_sample']],
    footer='Seed 91. Specimen 201 occupies a singleton pool. Specimen 80 has only 5% recall.',
    note='A positive recovered set does not imply a correct specimen assignment. In this run only 8 of the 160 observations from specimen 80 were recovered correctly. The automatic retry checks empty sets, not accuracy, because true labels are unavailable in real use. Specimen 201 requires no deconvolution of a mixed specimen population. Source: results/public_hcv_300/result.json.')
add('Clustering multiplier W changes recovery', kind='table',
    headers=['Fixed W','Correct / total','Accuracy','Empty specimen IDs'],
    rows=[[str(t['requested_w']),f"{t['correct_assignments']}/1040",f"{100*t['accuracy']:.2f}%",', '.join(m['samples'][i]['source_sample'] for i in t['deconvolution']['empty_samples']) or 'None'] for t in r['fixed_w_sensitivity']],
    footer='Seed 91, retries disabled. This compares settings within one algorithm.',
    note='W controls how many clusters GI requests. On this subset W=1 gives 50.10%, W=2 gives 71.44%, and W=3 gives 71.73%. Specimen 80 remains empty even at fixed W=3. The adaptive main experiment reaches W=4 for seed 91 and scores 72.40%. More clusters are not guaranteed to help. This is a sensitivity analysis, not an independent-baseline comparison. Source: results/public_hcv_300/result.json.')
add('Implementation and chapter fidelity', body=[
    'Python standard library for graph design, FASTA processing, clustering and evaluation.',
    'MAFFT 7.526 prepares the selected public sequence alignment.',
    'Documented changes: stopping-condition interpretations, bounded tabu search and queue refinement.',
    'An exact clique-cut oracle verifies small instances. It does not optimize the whole design.'],
    note='The code implements GPDA, OCBGRP tabu search, PD/IS, GI and kGEM from the chapter. It is not a verbatim reproduction. kGEM uses epsilon=0.01, squared-frequency tolerance 1e-9, maximum 500 inner and 100 outer iterations, and log-domain probabilities. Tabu uses 10,000 iterations per orientation and bounded tenure retries. The graph equations, feasibility and sample-separation constraints have verification tests. '+source)
add('Limitations and next steps', body=[
    'The 300-record interpretation remains provisional. The data represents only 8 specimens.',
    'All-pairs compatibility is an assumption. No laboratory pooling or sequencing-error simulation.',
    'One sequence occurs in multiple specimens. Clustering can merge or split specimen populations.',
    'Next: trace specimen 80’s misassignments and compare a separate recovery baseline.'],
    note='Our main conclusion is that fewer feasible pools do not guarantee accurate recovery. VSPD is NP-hard, and the implementation gives heuristic designs without a proved approximation ratio. The biological evidence covers one genotype-1 subset from one study. Source estimates are reconstructed haplotypes. Renormalizing frequencies after subsetting removes some original variant mass. A future study should vary one experimental factor at a time and verify what the professor means by 300 samples.')
add('References and project files', body=[
    'Skums et al. (2016). Pooling Strategy for Massive Viral Sequencing. Chapter 3, pp.57–83.',
    'Janiak et al. (2019). Scientific Reports. DOI 10.1038/s41598-019-49258-y.',
    'Caraballo Cortes (2019). HCV HVR1 sequence dataset. DOI 10.5281/zenodo.3266795. CC BY 4.0.',
    'Code and reproducible 300-record experiment: github.com/trilokpadhi/approx-algorithms-viral-pooling'],
    note='The chapter is the primary algorithm specification. The public dataset provides reconstructed HCV HVR1 sequences and frequency estimates. The repository includes subset provenance, per-specimen metrics, confusion matrices, and both the presentation source and its LaTeX version. No original copyrighted chapter PDF is distributed.')
slides[4]['footer']='Heuristic pool selection. The 1/2 guarantee applies only to the MaxCut initialization.'
(ROOT / 'presentation/slides.json').write_text(json.dumps(slides,indent=2)+'\n')
print('Prepared',len(slides)+1,'slides including the cover.')
