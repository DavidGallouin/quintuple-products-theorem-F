# Theorem F — standalone preprint

**David Gallouin — 28 December 2026 — version 1.0**

**Article:** theorem_F.pdf

This package contains the ternary root criterion for vanishing coefficients of a product of three quintuple products, its proof, and its corollary for sums of three positive squares. It is a standalone preprint, not peer reviewed. The criterion is sufficient; it does not assert a classification or a converse.

## Contents

- theorem_F.pdf — the complete article.
- source/ — LaTeX manuscript and its bibliography (including the generated bibliography).
- code/check_F.py — supplementary exact tests limited to the statements of Theorem F.
- results/check_F.txt — expected output from those tests.
- SHA256SUMS — integrity manifest for the package contents.
- .zenodo.json and CITATION.cff — suggested deposit and citation metadata.
- LICENSE and LICENSE-CC-BY-4.0.md — code and article/documentation licenses.

## Reproduction

From the directory where this archive has been extracted, run:

    sha256sum -c SHA256SUMS
    python3 code/check_F.py

The checker requires Python 3.8 or later and uses only the standard library. The results are deterministic. It enumerates the residue calculation modulo 12, checks the claimed residue classes of direct integer expansions through degree 30p, and checks the affine maps on sampled signed integer lifts. These computations supplement the written argument; they do not prove a converse.

To compare the output exactly (on a system with diff):

    python3 code/check_F.py > /tmp/check_F.txt
    diff -u results/check_F.txt /tmp/check_F.txt

To recompile the article with a working TeX installation:

    cd source
    pdflatex -halt-on-error theorem_F.tex
    bibtex theorem_F
    pdflatex -halt-on-error theorem_F.tex
    pdflatex -halt-on-error theorem_F.tex

The proof has not been independently reviewed by a human mathematician. Priority is not established; see the discussion of related work in the article. The bibliographic review is not exhaustive.

This research was conducted with the assistance of artificial intelligence.
