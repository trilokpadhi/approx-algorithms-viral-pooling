# Research presentation

16 main slides for approximately 12–15 minutes, followed by two backup slides.
Uses the full public HCV cohort and the saved research comparison. The historical presentations elsewhere in this folder describe earlier experiments.

## Overleaf

Upload `viral-pooling-research-overleaf.zip` as a new project, or open the published project linked here after import. Set `main.tex` as the main document and use pdfLaTeX.

Local build: `pdflatex main.tex` twice. The source is self-contained and uses standard Beamer, booktabs and pgfplots packages.

## Presentation structure

20 main slides and two backup slides. For a 15-minute talk, spend most time on the chapter pseudocode (slides 6–7), the worked structural example (slide 9), and results/guarantees (slides 15–18). Slide 10 supplies detailed oracle pseudocode for questions or a slower talk.

1. Title and motivation, 45 seconds.
2. Pool example and formal model, 90 seconds.
3. Compatibility and unresolved graphs, 45 seconds.
4. GPDA and OCBGRP pseudocode, 2 minutes.
5. Structural derivation, worked example and oracle procedure, 2 minutes.
6. Entropy and LP extensions, 90 seconds.
7. Recovery pipeline and public dataset protocol, 1 minute.
8. Pool counts, recovery tradeoff and compatibility sensitivity, 2 minutes.
9. Approximation claims and limits, 90 seconds.
10. Implementation and conclusions, 45 seconds.

The editable scientific illustrations show pool mixing, compatibility/unresolved graphs, the greedy loop and recovery flow. Native pgfplots charts show capacity versus pool count, the recovery tradeoff and compatibility sensitivity. All schematic examples are labeled as illustrations.

All numerical results come from `results/research_comparison/`. Primary reference is Skums et al., chapter 3, DOI 10.1002/9781119272182.ch3. The original copyrighted chapter is not redistributed.
