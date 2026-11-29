# Project presentation

A 16-slide presentation covering biological context, both initial graphs, the
optimization objective, GPDA and tabu search, deconvolution, and public HCV results.
The graphs and result tables are editable in the live presentation. Speaker notes
provide a plain-language explanation and source attribution.

## LaTeX / Overleaf

- `main.tex`: self-contained Beamer source, including editable TikZ diagrams.
- `viral-pooling-slides.pdf`: compiled presentation.
- `SPEAKER_NOTES.md`: presenter guidance, sources, and limitations.
- `viral-pooling-beamer.zip`: uploadable Overleaf source and speaker notes.

Choose **New project > Upload project** in Overleaf and select the ZIP. Set
`main.tex` as the main document and use pdfLaTeX. It requires standard Beamer,
TikZ, booktabs and tabularx packages. No external images or data files are needed.

Local build:

```sh
cd presentation
latexmk -pdf main.tex
```

## Dataset limit

The current working interpretation is exactly **300 public HCV haplotype records
from eight specimens**. The professor's intended meaning of “300 samples” remains
unconfirmed. The presentation makes this explicit. It does not describe these
records as 300 patient specimens.

The subset uses deterministic proportional allocation and within-specimen random
selection before measuring results. Five newly run sampling replicates give
71.77% mean assignment accuracy, ranging from 70.77% to 73.17%. Four pools cover
and distinguish eight specimens. Pooling and observations remain simulated.
One replicate leaves specimen 80 empty after the retry cap; every observation
nevertheless receives one assignment, so the errors are misassignments.

Sources and frequency-retention audit are in `data/public_hcv_300`; full numeric
results are in `results/public_hcv_300/result.json`. Earlier report files describe
the previous 338-record experiment and have not been silently relabeled as 300.
