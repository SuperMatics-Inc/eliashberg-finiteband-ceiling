# Readable revision

Status: README-only. The repository and inspected paper bundle contain no manuscript LaTeX, so no manuscript text or PDF was rewritten. The paper remains the 14-page preprint linked from the repository.

## Changes

- Added a plain-language summary and explicit scope paragraph at the top of `README.md`.
- Added a results table covering Theorems 1 to 3, Corollary 4, their main hypotheses, and the open exact-Hamiltonian question.
- Added the corresponding author email to the README summary.
- Added `figures/finiteband-ceilings.png` (1200 by 800 pixels), its vector PDF, and `figures/make_readme_figure.py`. The plot uses only the exact bound formulas from the manuscript. It plots no data points and is not a measurement or onset prediction.

## Pages and PDF

- Before: 14 pages in the external preprint; the clone had no manuscript PDF.
- After: 14 pages in the same unmodified external preprint; no revised manuscript PDF was produced.
- Final PDF: no revised PDF was produced. The unchanged public preprint bundle is `D:/dev/.cache/paperpipe/papers/doi_10.5281_zenodo.24364879/source/paper.pdf` (14 pages; SHA-256 `00c82582b3b0f7cded2002cb06b97888ba71ae1bc9e539bcd8918a2bf8419c11`).

## Verbatim check

The origin repository has no manuscript TeX or PDF, so there are no theorem-like environments to compare and the statement-multiset check is not applicable. The source-presence command and output were:

```text
git ls-tree -r --name-only origin/main | rg -i '\.(tex|pdf)$' || echo "No manuscript TeX or PDF in origin/main"
No manuscript TeX or PDF in origin/main
```

The exact check command and output were:

```text
D:/dev/.cache/venvs/paperpipe/Scripts/python.exe -c "from pathlib import Path; print('NOT APPLICABLE: paper/main.tex is absent' if not Path('paper/main.tex').exists() else 'paper/main.tex present')"
NOT APPLICABLE: paper/main.tex is absent
```

The acquired Zenodo preprint and repository README identify the model scope and source formulas used for the figure. No repository LaTeX source was available for a source-level comparison or build. A targeted `.tex` search for the title and DOI across `C:/dev/SuperMatics/science`, `D:/dev/scratch/papers-final`, `D:/dev/scratch/sci-release`, `D:/dev/scratch/release-v6-*`, and `C:/dev/wt` returned no matches; the paperpipe bundle also contains no LaTeX source.
