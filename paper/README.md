# LaTeX Manuscript Source (`paper/`)

This directory contains the complete self-contained LaTeX source and compiled PDF for:
*Coset Packing for Seven-Round AES-128: A 256-Fold Data Reduction in the Idealized DS-MitM Model*
by **Michał Glet**, **Kamil Kaczyński**, and **Ricardo Pontaza**.

## Directory Layout

- `aes-7r-128.pdf` — Precompiled 19-page IACR ePrint submission PDF (zero LaTeX/BibTeX warnings, zero overfull `\hbox` diagnostics).
- `main.tex` — Master manuscript (Sections 1–6, TikZ trail/state diagrams, Algorithms 1 and 2, complexity tables, and empirical summary).
- `experimental_appendix.tex` — Appendix A: complete local-hit tables (four- and five-round AES), paired XOR-layout and confirmatory chosen-ciphertext protocols, Small-AES (`SR(5,4,4,4)` and `SR(6,4,4,4)`) methods and Round-1 hyperplane derivation, and targeted seven-round implementation checks.
- `references.bib` — Primary-source-verified BibTeX database (`alpha` style).
- `EPRINT_METADATA.txt` — MathJax-formatted title, category, keywords, abstract, and pre-upload checklist for `https://eprint.iacr.org/submit`.

## Build Instructions

`main.tex` uses standard TeX Live packages (`amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `multirow`, `enumitem`, `caption`, `subcaption`, `xcolor`, `tikz`, `tcolorbox`, `microtype`, `hyperref`) and compiles cleanly under `pdflatex` + `bibtex`:

```bash
cd paper
pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex
bibtex aes-7r-128
pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex
pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex
```

Or via Docker from the repository root:

```bash
git archive --format=tar HEAD | docker build --target paper -t aes-coset-packing-paper -
docker run --rm -v "$PWD/out:/out" aes-coset-packing-paper
```

### Overleaf
1. Zip `main.tex`, `experimental_appendix.tex`, and `references.bib` and upload as a new Overleaf project.
2. Set the compiler to **pdfLaTeX** and main document to `main.tex`.
