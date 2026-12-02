# Research presentation

16 main slides for approximately 12–15 minutes, followed by two backup slides.
Uses the full public HCV cohort and the saved research comparison. The historical presentations elsewhere in this folder describe earlier experiments.

## Overleaf

Upload `viral-pooling-research-overleaf.zip` as a new project, or open the published project linked here after import. Set `main.tex` as the main document and use pdfLaTeX.

Local build: `pdflatex main.tex` twice. The source is self-contained and uses standard Beamer, booktabs and pgfplots packages.

## Speaking plan

1. Title (15 seconds): introduce the course project and participants.
2. Motivation (45 seconds): fewer sequencing preparations, with identification constraints.
3. Example (45 seconds): read the membership signatures and explain recovery.
4. Model (60 seconds): define every constraint and the minimization objective.
5. Graphs (50 seconds): distinguish fixed compatibility G from changing unresolved H.
6. Chapter algorithm (60 seconds): explain greedy cuts and the tabu-search bottleneck.
7. Structure (70 seconds): a(s-a) counts separated pairs, diminishing marginal gains support exact local allocation.
8. Entropy (50 seconds): explain the alternative score and balanced splits.
9. LP (55 seconds): restricted columns, dual guidance, heuristic pricing.
10. Dataset/protocol (50 seconds): real variants, simulated pooled observations, matched source budget.
11. Pool results (45 seconds): gains occur at T=4 only.
12. Recovery results (60 seconds): entropy saves pools while structure improves observed recall.
13. Sensitivity (40 seconds): include the seed-41 counterexample.
14. Approximation (70 seconds): distinguish the conditional greedy bound from the instance-specific 42/41 certificate.
15. Implementation/limits (40 seconds): reproduction safeguards and limits on biological interpretation.
16. Conclusions (40 seconds): explain the measured tradeoff and next experiment.

Target speaking time: approximately 13 minutes 35 seconds. Backup slides support questions on runtime and related work.

All numerical results come from `results/research_comparison/`. Primary reference is Skums et al., chapter 3, DOI 10.1002/9781119272182.ch3. The original copyrighted chapter is not redistributed.
