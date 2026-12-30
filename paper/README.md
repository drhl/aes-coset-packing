# LaTeX Manuscript Sources (`paper/`)

This directory contains the two synced LaTeX builds and compiled PDFs for:
*Coset Packing for Seven-Round AES-128: A 256-Fold Data Reduction in the Idealized DS-MitM Model*
by **Michał Glet**, **Kamil Kaczyński**, and **Ricardo Pontaza**.

## Directory Layout

### 1. Self-Contained Preprint (IACR ePrint / arXiv, 19 pages)
- `aes-7r-128.pdf` — Precompiled 19-page single-column preprint PDF (zero LaTeX/BibTeX warnings, zero overfull `\hbox` diagnostics).
- `main.tex` — Master manuscript (Sections 1–6, TikZ trail/state diagrams, Algorithms 1 and 2, complexity tables, targeted seven-round implementation checks in Section 4.4, and empirical summary).
- `experimental_appendix.tex` — Appendix A: binary XOR label placement criterion and 32,768-key paired test (`A.1`), extended 12-configuration reduced-round AES local-hit table and confirmatory 8,192-key chosen-ciphertext protocol (`A.2`), and Small-AES (`SR(5,4,4,4)`, `SR(6,4,4,4)`) methods, Round-1 hyperplane derivation, and bootstrap/TOST diagnostics (`A.3`).
- `references.bib` — Primary-source-verified BibTeX database (`alpha` style; shared identically with `paper/tifs/references.bib`).
- `EPRINT_METADATA.txt` — MathJax-formatted title, category, keywords, abstract, and pre-upload checklist for `https://eprint.iacr.org/submit`.

### 2. IEEE TIFS Journal Submission (`paper/tifs/`, 12 + 3 pages)
- `tifs/tifs_main.tex`, `tifs/tifs_main.pdf` — Double-column `IEEEtran` journal manuscript (12 pages, within the 13-page initial-submission limit; zero LaTeX/BibTeX warnings, zero overfull `\hbox`).
- `tifs/tifs_supplementary.tex`, `tifs/tifs_supplementary.pdf` — Accompanying 3-page `IEEEtran` Supplementary Material (Sections S-I–S-III, Table S-I; zero warnings, zero overfull `\hbox`).
- `tifs/references.bib` — Byte-identical BibTeX database (`IEEEtran` style).
- `tifs/TIFS_SUBMISSION_GUIDE.txt` — IEEE Author Portal metadata and upload checklist.

## Build Instructions

### Preprint (`paper/aes-7r-128.pdf`)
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

### IEEE TIFS (`paper/tifs/`)
Requires `IEEEtran.cls`, `IEEEtran.bst`, and `cite.sty`:

```bash
cd paper/tifs
pdflatex -interaction=nonstopmode -halt-on-error tifs_main.tex
bibtex tifs_main
pdflatex -interaction=nonstopmode -halt-on-error tifs_main.tex
pdflatex -interaction=nonstopmode -halt-on-error tifs_main.tex

pdflatex -interaction=nonstopmode -halt-on-error tifs_supplementary.tex
bibtex tifs_supplementary
pdflatex -interaction=nonstopmode -halt-on-error tifs_supplementary.tex
pdflatex -interaction=nonstopmode -halt-on-error tifs_supplementary.tex
```

### Overleaf
1. Zip `main.tex`, `experimental_appendix.tex`, and `references.bib` (or the contents of `paper/tifs/` for the IEEE TIFS build) and upload as a new Overleaf project.
2. Set the compiler to **pdfLaTeX** and main document to `main.tex` (or `tifs_main.tex`).
