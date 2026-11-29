"""Build the algorithms-focused 10–15 minute Beamer talk."""
from pathlib import Path
import json,re,zipfile
p=Path(__file__).resolve().parent
comparison=json.loads((p.parent/'results/algorithm_comparison/result.json').read_text())
source=(p/'main.tex').read_text()
oldframes=re.findall(r'\\begin\{frame\}.*?\\end\{frame\}',source,re.S)
head=source[:source.index('\\begin{document}')].replace('Graph design and HCV sequence recovery','A Test Cover approximation with a graph-based comparison').replace('\\date{November 29, 2026}','\\date{Approximation Algorithms Project}')
head=head.replace('\\inserttotalframenumber','14')
slides=[]
def frame(title,body,note,seconds):
    slides.append((title,body,note,seconds))
frame('Title and participants','@titlepage','We study how to choose a small collection of overlapping pools. This talk focuses on a graph-free Test Cover extension with a proved bound, and compares it with the chapter heuristic. We retain the original chapter implementation separately.',20)
frame('Motivation: fewer pools, identifiable specimens',r'''
@begin{itemize}@setlength{@itemsep}{4mm}
@item A specimen contains multiple viral sequence variants. A pool mixes several specimens.
@item Overlapping pool memberships give each specimen a binary signature.
@item We minimize pool count while requiring unique, nonzero signatures and capacity limits.
@item Main approach: sets and membership tokens. No supplied compatibility graph.
@end{itemize}''','A signature is a row of zeros and ones indicating which pools contain that specimen. Distinguishability is compulsory, not something we merely maximize. Biology motivates the design problem. We do not perform laboratory sequencing.',40)
frame('Our model: capacity-constrained Test Cover',r'''
Input: specimen IDs $V=@{1,@ldots,n@}$ and capacity $T$.
Let $@mathcal C=@{P@subseteq V:1@leq |P|@leq T@}$.
@[
@min_{@mathcal P@subseteq@mathcal C}|@mathcal P|
@]
@vspace{-4mm}
@begin{align*}
@bigcup_{P@in@mathcal P}P&=V &&@text{every specimen appears},@@
@forall u@ne v,@ @exists P@in@mathcal P:@ |P@cap@{u,v@}|&=1 &&@text{every pair is separated}.
@end{align*}
@small We omit biological incompatibilities. This is a special case of the chapter model.''','Capacity counts specimens per pool. The primary method takes no initial graph and uses all subsets of size at most T. This is mathematically equivalent to permitting complete compatibility in the chapter, but no graph is constructed. General Test Cover is NP-hard. That alone does not prove hardness of this symmetric all-subsets special case.',55)
frame('Reduction to Set Cover',r'''
The requirement universe contains two kinds of tokens:
@[
U=@{c_v:v@in V@}@ @cup@ @{s_{uv}:u<v@},@qquad q=n+@binom n2.
@]
Each candidate pool $P$ covers
@[
S(P)=@{c_v:v@in P@}@ @cup@ @{s_{uv}:|P@cap@{u,v@}|=1@}.
@]
@begin{itemize}@setlength{@itemsep}{3mm}
@item $c_v$ requires specimen $v$ to appear in at least one pool.
@item $s_{uv}$ requires at least one pool to distinguish $u$ from $v$.
@item Covering all tokens is exactly a valid pool design.
@end{itemize}''','This is the key course connection. Related Test Cover literature reduces separated pairs to Set Cover. We add specimen-coverage tokens to enforce nonzero signatures directly. Candidate pools are sets, not graph vertices or inferred biological clusters. Source: De Bontridder et al. (2002), section 2; chapter section 3.2.1.',60)
frame('Greedy chooses the largest remaining gain',r'''
@begin{enumerate}@setlength{@itemsep}{4mm}
@item Enumerate every candidate $P@in@mathcal C$. Set $R=U$.
@item Select $P^*=@argmax_{P@in@mathcal C}|S(P)@cap R|$.
@item Add $P^*$ to the design and remove its covered tokens from $R$.
@item Repeat until $R=@varnothing$.
@end{enumerate}
@vfill
@small Exact gain maximization is essential for the stated approximation proof.
Singleton candidates ensure that a feasible cover exists.''','We use deterministic ties: smaller pools first, then specimen-ID order. The implementation uses integer masks to represent token sets. Unlike chapter GPDA, which uses tabu search to choose a clique cut, this version scans every candidate and finds the true maximum remaining gain. It includes presence and separation in the same objective.',55)
frame('Small example: four specimens, capacity two',r'''
$V=@{A,B,C,D@}$ gives 4 presence tokens and 6 separation tokens.
@begin{center}
@renewcommand{@arraystretch}{1.25}
@begin{tabular}{lrrr}@toprule
Selected pool & New presence & New separations & Tokens left@@@midrule
$@{A,B@}$ & 2 & 4 & 4@@
$@{A,C@}$ & 1 & 2 & 1@@
$@{D@}$ & 1 & 0 & 0@@@bottomrule
@end{tabular}
@end{center}
Signatures: $A=110$, $B=100$, $C=010$, $D=001$.
@par@vspace{3mm}Every signature is distinct and nonzero. Three pools suffice.''','Initially the gains are six for any two-specimen pool. AB covers A and B and separates AC, AD, BC, BD. AC then covers C and separates AB and CD. Finally singleton D supplies its missing coverage. Two pools provide only three nonzero binary signatures, so three pools are optimal. This example follows the new Set Cover implementation, not a new biological dataset.',65)
frame('Approximation guarantee and proof idea',r'''
@begin{block}{Greedy Set Cover bound for the stated candidate family}
$|@mathcal P_{@mathrm{greedy}}|@leq H_q@,@mathrm{OPT}$,
where $H_q=@sum_{j=1}^{q}1/j@leq1+@ln q$.
@end{block}
@begin{enumerate}@setlength{@itemsep}{3mm}
@item If a chosen pool covers $g$ new tokens, charge each token $1/g$.
@item If an optimal pool has $r$ tokens still uncovered, greedy's gain is at least $r$.
@item Charges on that optimal pool sum to at most $H_q$.
@item Sum over the optimal pools to bound the number chosen by greedy.
@end{enumerate}
@small At $n=8$, $q=36$ and $H_{36}@approx4.175$. This is a worst-case bound.''','Each greedy iteration costs one and its new-token charges sum to one. For each optimal pool, order its tokens by coverage time. The remaining-token inequality yields harmonic charges, including ties covered together. The optimal pools cover U, so adding their charge bounds covers every token at least once. This is the standard Set Cover charging proof, adapted to our presence-plus-separation universe. We do not claim this bound for chapter tabu GPDA.',75)
frame('Lower bounds let us measure solution quality',r'''
Any valid design with $m$ pools satisfies
@[
m@geq @max@left@{@left@lceil@log_2(n+1)@right@rceil,
@left@lceil@nfrac nT@right@rceil,
@left@lceil@frac{2n}{T+1}@right@rceil@right@}.
@]
@begin{itemize}@setlength{@itemsep}{3mm}
@item $2^m-1@geq n$: we need $n$ distinct nonzero signatures.
@item $mT@geq n$: all specimens must appear.
@item At most $m$ signatures have weight one, so $mT@geq2n-m$.
@end{itemize}
@small If a feasible design meets a lower bound, its pool count is optimal.''','The third argument counts total memberships. There can be no more than m specimens appearing in exactly one pool because their single-one signatures must differ. The other specimens need at least two memberships. Combining that with capacity proves the bound. These are our elementary certificates, separate from the generic approximation theorem.',55)
frame('Enumeration is exact but limits scalability',r'''
@[
K=@sum_{k=1}^{@min(T,n)}@binom nk.
@]
@begin{itemize}@setlength{@itemsep}{4mm}
@item At $n=8,T=4$: only 162 candidate pools and 36 requirements.
@item Fixed $T$: $K=O(n^T)$, polynomial in $n$.
@item Variable $T$: up to $2^n-1$ candidates, exponential in $n$.
@item Precompute token masks, then scan all candidates at each greedy step.
@end{itemize}
@vfill@small The code rejects more than 200,000 candidates. It never silently samples them.''','The straightforward implementation constructs K masks over q tokens, then takes at most q greedy steps. Mask operations have a cost depending on the number of machine words in q. We cannot call this scalable simply because eight specimens are fast. The guarantee is polynomial in the explicit candidate list and polynomial in n for fixed capacity.',40)
frame('Public data and the unit of sample size',r'''
@begin{itemize}@setlength{@itemsep}{3mm}
@item Full public deposit: 1,584 HCV HVR1 records in 101 specimen files.
@item Our experiment: 300 records from 8 specimens, 18.94@% of records.
@item Selected sequences align to 180 positions. Source: Janiak et al. (2019).
@item Pool design operates on 8 specimen IDs. Sequence strings do not affect its objective.
@end{itemize}
@vfill@small The professor's intended unit for ``300 samples'' remains unconfirmed.
Real sequences, simulated mixtures. Zenodo DOI 10.5281/zenodo.3266795.''','A patient can contribute many viral variants. We must not turn 300 variants into 300 graph vertices and then call them 300 patients. We use public reconstructed haplotypes, not original CDC data. The source subset is deterministic rather than representative. The chapter used 155 specimens for simulation and seven specimens in a laboratory validation.',45)
rows='\n'.join(f"{r['capacity']} & {r['candidate_count']} & {r['graph_free']['count']} & {r['chapter_gpda']['count']} & {r['optimal_pool_count']} & {r['graph_free']['ratio_to_optimum']:.2f}@@" for r in comparison['capacities'])
frame('Measured pool counts versus certified optimum',r'''
Eight specimen IDs. Both methods allow exactly the same pools.
@begin{center}@small@renewcommand{@arraystretch}{1.3}
@begin{tabular}{rrrrrr}@toprule
$T$ & Candidates & Greedy & GPDA & OPT & Greedy/OPT@@@midrule
'''+rows+r'''
@bottomrule@end{tabular}@end{center}
@begin{itemize}@setlength{@itemsep}{3mm}
@item At $T=3$, both heuristics use 5 pools although 4 suffice.
@item At $T=4$, both return the same pool family with 4 pools.
@end{itemize}
@small GPDA receives complete $G$ only in this comparison. No superiority claim.''','These are actual executed design results. Each OPT value has a feasible witness and a matching lower bound. The ratio here is measured on this instance, not a worst-case theorem. One-pool-per-specimen uses eight pools. At T=4 we reduce that count by half, but this is not proof of a fifty-percent monetary cost saving. The results file saves incidence counts as a secondary metric.',60)
frame('A concrete case where greedy is nonoptimal',r'''
For $n=8,T=3$, the following 4 pools are feasible:
@[
@{A,E,H@},@quad @{B,E,F@},@quad @{C,F,G@},@quad @{D,G,H@}.
@]
@begin{center}
@begin{tabular}{lrrrrrrrr}@toprule
Specimen & A&B&C&D&E&F&G&H@@@midrule
Signature &1000&0100&0010&0001&1100&0110&0011&1001@@@bottomrule
@end{tabular}
@end{center}
@begin{itemize}@setlength{@itemsep}{3mm}
@item Capacity holds and all signatures are distinct and nonzero.
@item Information lower bound: $@lceil@log_2 9@rceil=4$.
@item Therefore OPT=4, while greedy uses 5: ratio $5/4=1.25$.
@end{itemize}''','This is the central approximation example: a concrete failure to reach optimum even with exact greedy gain. These pools are a verification certificate, not an optimizer that our greedy algorithm discovers. The graph method also returns five here. Names A to H correspond to internal IDs zero to seven.',55)
frame('What follows the chapter, and what changes',r'''
@begin{tabularx}{@textwidth}{lXX}@toprule
 & Chapter implementation & Main course extension@@@midrule
Input & Compatibility graph $G$, capacity & Specimen IDs, capacity@@
Selection & GPDA with tabu clique-cut search & Exact greedy gain over explicit pools@@
Requirements & Pair separation, coverage repair & Separation and coverage tokens together@@
Guarantee & $1/2$ for MaxCut initialization only & $H_q$ for this Set Cover model@@
@end{tabularx}
@vfill@small Related work: De Bontridder et al., Test Cover (2002), @S2.
Our extension is not claimed as the chapter's original algorithm.''','The chapter itself describes GPDA as heuristic. Its internal MaxCut guarantee does not transfer to the final number of pools after tabu search, clique constraints and trimming. We do not copy a prebuilt initial compatibility graph into the main method. Graph-free here describes inputs and representation, not mathematical independence from cut-cover formulations. The models are equivalent when all pairs are allowed.',60)
frame('Conclusions and limitations',r'''
@begin{itemize}@setlength{@itemsep}{4mm}
@item Main contribution: a graph-free Set Cover formulation with a stated bound and proof.
@item Actual comparison: optimal counts at $T=1,2,4$, a 1.25 observed ratio at $T=3$.
@item Omitting compatibility constraints limits biological interpretation.
@item Next comparison: construct restrictions from independent metadata, then filter candidates.
@end{itemize}
@vfill@small 25 tests pass. Lower pool count and sequence-recovery accuracy are separate outcomes.''','We should confirm the professor accepts the unrestricted-mixing model rather than treating their comment as a fully specified requirement. Real titers and epidemiological exclusions would justify compatibility restrictions. Sequence-distance rules could be exploratory proxies only, with disclosure of data availability and possible pre-sequencing information leakage. We have no claim that graph-free is biologically superior. Stop here for the main talk.',45)
# Correct shorthand used only to make the equation readable in this generator.
head=head.replace('\\usepackage{lmodern,booktabs,tabularx,tikz}','\\usepackage{lmodern,booktabs,tabularx,tikz}\n\\DeclareMathOperator*{\\argmax}{arg\\,max}')
def convert(s):return s.replace('@','\\').replace('\\nfrac nT','\\frac{n}{T}')
out=head+'\\begin{document}\n'
notes=['# Algorithms-focused presentation notes','',f'Target speaking time: **{sum(x[3] for x in slides)//60} min {sum(x[3] for x in slides)%60} sec** for 14 main slides. Three backup slides follow.','For a 10-minute slot, shorten the biological context, complexity discussion and proof explanation.','']
for i,(title,body,note,seconds) in enumerate(slides,1):
    start='\\begin{frame}[t]{'+title+'}\n' if i>1 else '\\begin{frame}\n'
    out+=start+convert(body)+'\n\\note{Suggested time: '+str(seconds)+' seconds. '+note+'}\n\\end{frame}\n'
    notes += [f'## {i}. {title} ({seconds} seconds)','',note,'']
out+='\\appendix\n\\setbeamertemplate{footline}{\\hfill Backup\\hspace{4mm}\\vspace{3mm}}\n'
out+=convert(r'''@begin{frame}[t]{Backup: references}
@small@begin{itemize}@setlength{@itemsep}{4mm}
@item Skums et al. (2016). Pooling Strategy for Massive Viral Sequencing, @S@S3.2.1--3.2.3. DOI 10.1002/9781119272182.ch3.
@item Skums et al. (2015). Computational framework for next-generation sequencing of heterogeneous viral populations using combinatorial pooling. DOI 10.1093/bioinformatics/btu726.
@item De Bontridder et al. (2002). Approximation algorithms for the test cover problem. SPOR Report 2002-10, @S@S2--3.
@item Janiak et al. (2019), DOI 10.1038/s41598-019-49258-y. Public dataset: Caraballo Cortes (2019), DOI 10.5281/zenodo.3266795, CC BY 4.0.
@end{itemize}
@note{The chapter is the original algorithm specification. The Test Cover report motivates our extension. It also provides a specialized two-phase bounded-test algorithm that we have not implemented. The public HCV data is a substitute for the original CDC collection.}
@end{frame}
@begin{frame}[t]{Backup: downstream sequence recovery}
@begin{itemize}@setlength{@itemsep}{4mm}
@item Existing pipeline: pool deconvolution calls generalized intersection and kGEM clustering.
@item On the 300-record public subset: mean assignment accuracy 71.77@% across 5 sampling seeds.
@item At $T=4$, both design algorithms choose the same unordered pool family.
@item The accuracy belongs to the existing GPDA pool order and simulation. It is not an independent graph-free result.
@end{itemize}
@vfill@small Unique membership signatures enable identification but do not ensure correct clustering.
@note{Original protocol: 80 observations per included specimen per pool, 1040 total observations per run, W starts at two and can retry through four if a specimen is empty. Simulated mixtures of real reconstructed variants. Recovery varies across specimens. Avoid comparing this accuracy directly with the chapter's experiments.}
@end{frame}
''')
out+=oldframes[2].replace('The chapter uses two graphs at the start','Backup: the chapter uses two graphs')+'\n\\end{document}\n'
(p/'talk.tex').write_text(out)
(p/'TALK_NOTES.md').write_text('\n'.join(notes))
(p/'OVERLEAF_README.md').write_text('# Algorithms-focused presentation\n\nCompile talk.tex using pdfLaTeX. There are 14 main slides (12 min 10 sec suggested timing) and 3 backup slides. TALK_NOTES.md has a speaking guide.\n\nThe main method is a Test Cover / Set Cover extension with coverage tokens. It takes no initial graph. Chapter GPDA is a separate comparison under complete compatibility. This changes the algorithm and omits biological mixing restrictions; it is not an exact reproduction of the chapter. See results/algorithm_comparison/README.md in the repository for proof, scope and measured results.\n\nDo not confuse 300 sequence records with 300 specimens. The public subset contains 8 specimens.\n')
with zipfile.ZipFile(p/'viral-pooling-talk-overleaf.zip','w',zipfile.ZIP_DEFLATED) as z:
    for name in ['talk.tex','TALK_NOTES.md','OVERLEAF_README.md']:z.write(p/name,name)
print(len(slides),'main slides;',sum(s[3] for s in slides),'seconds; 3 backup slides')
