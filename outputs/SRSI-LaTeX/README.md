# SRSI paper LaTeX project

This repository-ready project is the LaTeX conversion of `SRSI_paper_final.docx`.
It preserves the paper text, numbered sections, figures, tables, captions, and
reference list while replacing Word-specific layout constructs with standard
LaTeX environments.

## Overleaf

1. Upload the project ZIP as a new project.
2. Set `main.tex` as the main document if Overleaf does not detect it.
3. Use the pdfLaTeX compiler. Overleaf's `latexmk` build will run BibTeX as
   needed.

## Local compilation

With a conventional TeX distribution:

```sh
latexmk -pdf main.tex
```

The project also compiles with Tectonic:

```sh
tectonic main.tex
```

## Structure

- `main.tex` -- research-article front matter, packages, and document assembly
- `sections/` -- modular paper sections
- `figures/` -- extracted and descriptively renamed source figures
- `references.bib` -- BibTeX database reconstructed from the Word references
- `latexmkrc` -- repeatable local/Overleaf-compatible build settings
