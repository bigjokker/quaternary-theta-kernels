# Quaternary theta kernels

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25858532.svg)](https://doi.org/10.5281/zenodo.25858532)

**bigjokker · Research preprint · Version 0.2.2 · 31 December 2026**

Two pairs of lattices can have exactly the same vector counts at every norm. Can counts of rank-two sublattices tell them apart? For four lattices of determinant 605, just one lattice contains a plane of determinant three. This example leads to a signed product formula involving coefficients of a modular form of weight 3/2.

## Read the papers

[**A signed product formula for plane counts in quaternary theta kernels**](article/signed-law.pdf) · 9 pages · [TeX](article/signed-law.tex)

Start here for the four matrices, the count by hand, the sign and the local factor at the level prime. The article derives the product formula from specific results of the reference and explains how to count saturated planes by inversion. The two calculations at determinant 12 distinguish the conductor correction from the passage to saturated planes.

[**Sublattice counts on quaternary theta kernels and central values of base-change L-functions**](reference/paper.pdf) · 467 pages · [TeX](reference/paper.tex) · [Statement index](reference/statements.csv)

The reference contains the proofs, including the local comparisons, norm identities and separation of newforms. Page 2 works through four small determinants. Page 3 gives a guide to the proofs. The PDF bookmarks include all 374 numbered statements and all six tables.

| To investigate | Start in the reference |
| --- | --- |
| The line of the base change | Theorem 3.2 and Corollary 6.15 |
| Why the signs can be chosen coherently | Theorem 5.9 |
| The normalization of the norm | Theorem 6.14 |
| Counts when a prime square divides the determinant | Corollary 6.54 and Theorems 6.66 and 6.94 |
| The signs at levels 43 and 79 | Computation 6.60, page 150 |
| The comparison on a single orbit | Theorems 7.26 and 7.65 |
| The signed product and its vanishing cases | Theorems 7.119, 7.151 and 7.164 |
| What changes for nonfundamental discriminants | Theorem 7.167 |
| Elliptic curves over real quadratic fields | Section 10 and Table 5 |

## Try the example

Use Python 3.10 or later from the directory containing this file. These commands use the standard library.

```sh
python -I -B verify/integrity.py
python -I -B verify/check_605.py
```

The second command counts planes by exterior products and writes `verify/counts_605.csv`. The expected output is [available here](verify/evidence/counts_605.csv). In the row for 12 the weighted count is −1/8, the corrected product is −3/8 and the saturated count is 1/4. All 1,000 eligible determinants through 2,000 pass both comparisons.

See [Verification](VERIFY.md) for the other tests, the SageMath calculations, expected outputs and PDF build instructions. [Sources and revisions](SOURCES.md) describes what changed, the origins of the data and the boundaries of the evidence.

## Changes in this edition

Computation 6.60 now gives the sign for each embedding at levels 43 and 79. At both levels only the rational newform has negative sign. The new check via modular symbols also recovers the four characteristic polynomials printed on page 150.

The reference explains how the ideal classes give the local lattice genera in Theorem 6.30 and how the complement acquires its scale at the division prime. The negative root number case follows from a vanishing theorem. The signed product theorem retains its positive root number hypothesis.

Two [optional checks](VERIFY.md) cover these signs and the class-by-class experiments in Computations 6.56 and 6.95. The check at level 43 also shows how all 25 nonempty targets in the sample can have zero weighted count. Both papers use the same edition number. The 374 statement numbers and labels in the reference are unchanged.

## Status and citation

The author used AI assistance for research, proof development, programming, tests and writing. Review to date has been internal and AI-assisted. The general theorems require mathematical review beyond the finite tests. The reference identifies its external inputs and the conjectures that remain open.

Please cite the relevant title, author and version. Both papers and the verification files form one edition. See [CITATION.cff](CITATION.cff) for the reference citation and [LICENSE.md](LICENSE.md) for the terms covering the text, data and programs.
