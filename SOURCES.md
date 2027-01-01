# Sources and revisions

## Edition 0.2.2

Two further internal readings covered the 69 numbered statements from 6.28 to 6.96. They used edition 0.2.1, reference PDF SHA-256 `ef54ffd54e45a6ec903117de6f3e30c879eb647949f5cbf7112192e125c5fe1f`.

- Theorem 6.30 now explains the equivalence of the two genus descriptions, the normalization of a hyperbolic pair, the scale at the division prime and the test functions in the Siegel–Weil step. Propositions 6.33 and 6.35 include the local justification for the ramified case and the coprimality used in the genus character.
- Computations 6.31 and 6.37 identify sample overlap and the 210 fitted cases among 377. In the discussion of Proposition 6.33, the local sign forces the count to vanish in all 99 cases. A threshold on 96 numerical values is reported separately.
- Computation 6.60 corrects a statement that assigned the same sign to all embeddings at levels 43 and 79. The 49 vanishing counts at level 43 refer specifically to 43a. The negative root number cases in Remarks 6.32, 6.55, 6.63 and 6.96 and Question 6.65 use Theorem 4.3.
- Remark 6.73 includes the coefficient weight and all the square divisors in the comparison with the Koecher–Maass series. The higher-power arguments distinguish the local part of the content from the full content. Theorem 6.94 and Remark 6.96 give the zero-exponent convention and both multipliers at the level prime.
- The main conclusions and constants are unchanged. The companion cites this edition. See [VERIFY.md](VERIFY.md) for two new checks and their dependencies.

## Edition 0.2.1

This revision follows a review of version 0.2.0. Its reference PDF had SHA-256 digest `d945e32b7ddfc5edf8f52c5fc0c6a47702b376ff067547fdb794eac78ad81667`. The edition retains the main theorem and the 374 reference statement numbers.

- The introduction and Section 7.9 now identify the sum of the signed comparison identities. The cubic moment enters at a later step. The argument for absolute values specifies real vectors and its range of discriminants.
- Remark 7.165 distinguishes two comparison factors in the relative sign and the selection factors for different Hecke indices and genera. For an index of eleven the incorrect selector would discard a nonzero right-hand contribution. Section 11.2 gives the example. The weight comparison in Lemma 7.150 is now cited consistently.
- Remark 4.7 separates the finite local signs from the use of the product formula. Lemma 5.4 explains the quadratic form at 2. Computation 6.31 distinguishes exact counts from small numerical central values. Computation 10.7 gives the reduction argument for trivial torsion on E5 and E6.
- The companion keeps the same normalizing constant throughout the conductor argument. Its proof of Proposition 2 treats both possible valuations at 2 for an even fundamental discriminant.
- The verification programs include an independent enumeration of individual orbits, the exact eigenvectors for five lines, a separate 2-descent and the coordinates and Gram matrices for all 440 ray representatives. In the basis reduction routine the first squared length is now stored as a rational number even when the correction sum is empty. The previous integer division in Python could produce a floating-point quotient on the next step and lose precision on large ideals.

## Edition 0.2.0

The reference develops the 28 December 2026 manuscript, version 0.1. The SHA-256 digest of the source PDF was `3bfc425c54b7ab82e0a44d64f2b4ff0f865fb6b7f5e1ea1d722a5ecbce492755`. All 374 numbered statements retain their numbers and primary TeX labels. Cite the statement number when comparing editions.

- The abstract states the factor at the level prime and the hypothesis on the untwisted central value. The four-class calculation makes the factor visible at determinants 4 and 11.
- The opening pages give a worked example, a route to the main results and a notation guide. The sections on the norm and product laws identify the supporting arguments. The proofs distinguish the single-orbit identity, the sum over orbits and the cases of higher Hecke index.
- Computation 6.31(4) specifies the nonzero sample for the numerical quotient. Part (5) counts each triple once. Its nine genera give 215 cases of one sign and 204 of the other. The wider samples overlap. Their reported sizes cannot be added to obtain a count of distinct triples.
- Section 10 separates evidence for independence, rank, height and generation. Computation 10.7 includes a direct check for the fifth curve. Section 11 identifies the tests that accompany this edition.
- The companion article derives the formula for saturated planes by inverting the conductor relation and the index count. It relies on the reference for the signed comparison, the norm and the identification of the modular forms.

## Origins of the files

All calculation files in this package come from the author's project. The [bibliography](reference/refs.bib) and the citations beside each result in the reference give the mathematical sources.

| Material | Origin and processing |
| --- | --- |
| [Lattice algorithms](verify/lattice.py), [example](verify/example_5_11.py), [two-level](verify/law_check.py) and [higher-level](verify/law_check_types.py) tests | Revisions of the original verification programs. Vector enumeration now uses integer bounds from rational completions of squares. The extra cases with d dividing D are checked on each run. |
| [Operators](verify/check_operators.py) | A separate implementation developed during the internal readings. The program constructs classes, matrices and counts from the Gram formula in §11.1. It uses the five-genus ranges specified in Computations 6.56 and 6.95. It also recounts the 49 targets for the line of 43a in Computation 6.60. It does not import the earlier lattice routines. |
| [Sign check](verify/check_signs.py) | A rational modular-symbol calculation developed during the same review. Its sign multiplicities and polynomials at 43 and 79 were also compared with SageMath. |
| [Table records](verify/expected.json) | Arguments and comparison fields from the original suite, omitting elapsed time. The revised programs reproduce the saved mathematical fields. |
| `BRANDT_*.json` in [data](verify/data/) | Type data for seven rational newforms, regenerated with [brandt_types.py](verify/brandt_types.py). |
| `s2_toric_*.json` in [data](verify/data/) | Class representatives, eigenvectors and ideal maps for discriminants 53, 353 and 389. Reconstructed with [toric_map.py](verify/toric_map.py). |
| [Numerical fit](verify/data/fit.json) | Selected fields from seven archived `W5_d*_r*.json` computations. These retain the values used in the quotient comparison. The original evaluation of the L-functions is outside this package. |
| [Curve data](reference/sec8_2_curves.tex) | The working input for the point and rank tests is the typeset source for Table 5. [traces_257.json](verify/data/traces_257.json) contains the prime, splitting and expected eigenvalue fields from the original trace calculation for the sixth curve. |
| [First five descents](verify/descent.py) and [sixth descent](verify/descent_odd.py) | Adapted from the project's explicit number-field descent routines `task4_unconditional.py` and `certify_E6_unconditional.py`. [check_ranks.py](verify/check_ranks.py) runs them against the displayed models and points. |
| [Evidence](verify/evidence/) | Five CSV files and three JSON reports for the original descent, the second descent and the reduction calculations. The tests in [VERIFY.md](VERIFY.md) specify which quantities are compared exactly. |

## Which calculations share inputs?

Three genera occur in both operator tests. Counts and matrices for each such genus are computed once and used in both comparisons. The two totals describe distinct experiments and should be reported separately. The sign check tests the sign spaces, selected Hecke polynomials, dimension totals and the coefficient of 43a at 3 in Computation 6.60. The original numerical eigenvector runs remain outside this edition.

The historical experiments of Computation 6.27 and parts (1)–(4) of Computation 6.31 used a single implementation. Its central values are inputs for the recovered numerical quotient check. Part (5) contains three sets of class-number tests. The nine-genus sample used the same family of enumeration programs as the verification package. The nineteen-genus sample used the implementation of parts (1)–(4). The eleven-genus sample used a separately written enumeration. Some genera occur in several samples. The older nine-genus records repeated 33 triples at (41,37). The 419 rows supplied here count each distinct triple once. The formula uses 6, 4 and 2 proper automorphisms at D equal to 3, 4 and greater than 4 respectively.

For the period sums, the representative coordinates and the Gram matrices are new outputs of the SageMath calculation. After removing those fields, all the previous records, including the class indices, norms and signatures, agree with version 0.2.0. The standard-library implementation reconstructs each lattice from the representative. The choice and completeness of the ray representatives still depend on PARI.

## Limits of the checks

A second enumeration tests the determinant-605 example independently of the reduced-form counting program. Some other tests use shared lattice routines, supplied bases or archived numbers. Agreement of those tests alone does not give independent proof of the common inputs.

The verification suite covers selected computations. Section 11.3 identifies historical experiments beyond its scope. In particular it does not reproduce every large search, every numerical central value, the proprietary computer algebra sessions or analytic orders inferred using the Birch and Swinnerton-Dyer formula. A finite range of agreement cannot decide a conjecture. The reference states the hypotheses for the converse and the extent of each orbit comparison.
