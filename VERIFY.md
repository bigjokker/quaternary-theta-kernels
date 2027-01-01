# Reproducing the calculations

Run commands from the directory containing this file, in a writable copy. Use Python 3.10 or later. The standard-library tests were run with CPython 3.11.9. The optional SageMath tests were run with SageMath 10.9 on Linux. Enable assertions throughout. Python's `-O` option suppresses some of the mathematical checks.

## Five minutes with the paper

```sh
python -I -B verify/integrity.py
python -I -B verify/run.py --quick
python -I -B verify/check_605.py
```

The first command checks the SHA-256 digest of each file listed in [SHA256SUMS](SHA256SUMS). This detects changes relative to the manifest. The manifest cannot authenticate its own origin.

The second command runs the example in Computation 10.2. It starts with one Gram matrix, reconstructs the genus by neighbours and enumerates reduced binary forms. It checks all 122 fundamental cases through 400, including 20 divisible by 5. Among those 20 only 15, 115 and 335 have nonzero weighted count.

The third command starts with all four Gram matrices and enumerates primitive decomposable bivectors up to sign. It uses exact rational bounds and counts sublattices inside each saturated plane. The predicted count uses two ternary theta series. Inspect [the resulting rows](verify/evidence/counts_605.csv) alongside Sections 6–8 of the article.

| D | Counts in the four lattices | Weighted | Conductor sum | Saturated |
| ---: | --- | ---: | ---: | ---: |
| 3 | 0, 0, 0, 1 | −1/8 | −1/8 | −1/8 |
| 4 | 0, 1, 0, 0 | 1/8 | 1/8 | 1/8 |
| 11 | 1, 1, 0, 0 | 1/4 | 1/4 | 1/4 |
| 12 | 0, 2, 0, 3 | −1/8 | −3/8 | 1/4 |

For 12, the conductor sum adds twice the count at 3. Removing the three index-two sublattices in the saturated determinant-three plane gives the last column. Over the full range there are 611 fundamental and 389 nonfundamental discriminants. Both comparisons should report zero mismatches.

## Table runs and five example checks

```sh
python -I -B verify/run.py --jobs 4
python -I -B verify/check_examples.py
python -I -B verify/integrity.py --examples
```

The first command runs the worked example and 27 table calculations. Use `--jobs 1` to run sequentially. On the test machine the four-worker run took about five minutes. Each table run is compared field by field with [expected.json](verify/expected.json), excluding elapsed time. The example has its own checks. Expect `Passed 28 runs.`

- **Table 3** contains 22 runs with bound 300. The product test with the cubic moment also covers the cases with d dividing D. The test of one constant across the sample uses only d not dividing D. The separate column involving the seed functional is a diagnostic.
- **Table 6** contains five runs with bound 400. At levels 11 and 19 the checks also test the extra cases with d dividing D.
- The main ranges across both tables have 2,517 cases, including 841 nonzero counts. All 161 additional cases with d dividing D agree. These are counts across runs. The worked example overlaps the table ranges.

The second command runs five programs. They write CSV files directly in `verify/` and replace any previous scratch outputs of those names. The third command compares them with [the supplied evidence](verify/evidence/). It allows floating-point tolerance only in numerical fields of the quotient test. Expect 1,822 data rows across five CSV files.

| Program in `verify/` | What it checks | Scope |
| --- | --- | --- |
| [check_605.py](verify/check_605.py) | [1,000 plane counts](verify/evidence/counts_605.csv) | The theta relation is also checked through exponent 60. Its proof for all exponents uses the reference. |
| [check_631.py](verify/check_631.py) | [419 triples](verify/evidence/cases_631.csv) in Computation 6.31(5) | Rebuilds nine genera and checks the mass-weighted count against the class-number prediction. The two signs occur 215 and 204 times. The option `--ranges` only counts cases. |
| [check_quotients.py](verify/check_quotients.py) | [377 numerical records](verify/evidence/quotients_631.csv) in Computation 6.31(4) | Recomputes quotients from archived values. There are 210 nonzero fits with maximum relative error below 3.9 × 10⁻¹², 161 zero counts with usable denominator and six small twisted values omitted from division. Applying the fit without its restriction gives 161 discrepancies. |
| [check_curves.py](verify/check_curves.py) | [18 reduction witnesses](verify/evidence/curve_checks.csv) for Table 5 | Parses the six models and twelve points directly from the TeX table. Tests membership and independence by reduction. Each curve has two independent rows modulo two and a reduction of odd order. |
| [check_periods.py](verify/check_periods.py) | [Eight period sums](verify/evidence/period_checks.csv) in Proposition 10.9 | Verifies class and eigenvector data, uses commutation once the common eigenspace is a line, checks vanishing of the plane counts through 300 and sums the supplied ideal maps. |

The 161 discrepancies in the quotient experiment and the 161 successful extra table checks concern different samples. The numerical experiment takes the L-values in [fit.json](verify/data/fit.json) as input. Small numerical values alone cannot establish exact vanishing.

## Additional standard-library checks

```sh
python -I -B verify/check_additional.py
```

This command runs six more tests. Use the individual scripts below for detailed output. All use Python 3.10 or later. Give `reduce_curves.py` a new JSON output path. The other five take no arguments.

| Script | Expected result |
| --- | --- |
| [check_orbit.py](verify/check_orbit.py) | 24,799 pairs (D,A) with D through 99 and A between 0 and 10D. There are 168 nonzero right sides. At D = 27 and A = 72 the uncorrected sum vanishes, while the conductor-corrected contribution equals −3/4. |
| [check_composite.py](verify/check_composite.py) | For (d,r,n,D) = (21,5,11,3) and nA₁ = 60, the selection factor at A₁ is 0 and the one at nA₁ is 1. The right sum has absolute value 1/2. This test only enumerates the right side. |
| [check_phases.py](verify/check_phases.py) | A level-23 calculation distinguishes the two comparison factors in Remark 7.165(3) via a character of order 22. |
| [reduce_curves.py](verify/reduce_curves.py) | [Independent reduction calculations](verify/evidence/reductions.json) for all six printed models, including the conductor primes, trace data, evidence of independence, torsion bounds and the triple relation on E1. The input copy is checked against the TeX table. |
| [check_ideals.py](verify/check_ideals.py) | Checks the integral ideal property, index, norm character, fixed Gram matrix up to isometry, and assigned lattice class for each of 440 representatives. |
| [eigenlines.py](verify/eigenlines.py) | Reconstructs 356 classes at (157,19) and 316 at (257,11). For each of five eigenvalue lists, reduction modulo 1009 bounds the joint nullity above by one. An exact nonzero integer solution checked at 2, 3, 5 and 7 gives the opposite bound. |

In the toric data, each `power_basis` array gives four generators as rows of rational coefficients on the powers 0 through 3 of θ = √d + √(−m). Here m is 1 or 5. The field discriminants d and −4m are coprime, so the products of the two quadratic integral bases form an integral basis. The Python check converts to that basis, tests closure under the two ring generators, constructs the quaternion ideal and takes the fixed sublattice using integer row operations. The choices of ray representatives and completeness of the ray class lists are checked in the SageMath run.

## Additional checks for Section 6

These programs use SymPy. The operator program also uses NumPy. The tested versions were SymPy 1.14.0 and NumPy 2.2.6 with CPython 3.11.9. Run from the project root with assertions enabled. Neither script downloads data or writes files.

```sh
python -I -B verify/check_signs.py
python -I -B verify/check_operators.py
```

[Sign check](verify/check_signs.py) builds the plus space of modular symbols over the rationals. It restricts to the kernel of the boundary map. On that subspace the root number is the negative of the Fricke eigenvalue W. The two columns below count embeddings and give the characteristic polynomial of the Hecke operator at 2. The script also checks the totals of 125 and 99 character lines in the two groups of genera in Computation 6.60.

| Level | Negative sign, W = 1 | Positive sign, W = −1 |
| --- | --- | --- |
| 43 | 1 · t + 2 | 2 · t² − 2 |
| 79 | 1 · t + 1 | 5 · t⁵ − 6t³ + 8t − 1 |

The sign check also computes the coefficient at 3 of the rational form 43a. Its value is ?2. Since 3 splits in the field of discriminant 13, the corresponding neighbour eigenvalue is 4. The operator check finds that eigenspace is a line in the genus of 55 classes. The involution negates the line and fixes the count vectors. Their weighted pairings with the line are zero.

[Operator check](verify/check_operators.py) constructs the genus from a single Gram matrix, checks its mass and compares the predicted vector with the counts in every class. It uses integral bounds for short vectors and counts reduced basis pairs, including the equal-length and hexagonal cases. The seed may itself be nonfundamental. The tests apply at the fixed inputs and bounds in the file.

| Computation | Sample | Expected comparisons |
| --- | --- | --- |
| 6.56 | First five genera, target determinant through 1,600 | 403 cases for a good prime, 56 at d, 5 for two good primes and 6 for a good prime with d. All 470 pass. Reversing the character signs changes 66 predictions. |
| 6.60 | D = 43t for 1 ? t ? 50, excluding t = 43 | All 49 weighted sums vanish. The 25 eligible determinants have nonzero count vectors. The other 24 are excluded modulo 4. |
| 6.95 | All 350 eligible determinants through 700 in each of five genera | All 1,750 vectors agree in either operator order. Of the 1,015 nonzero vectors, 403 have conductor greater than one. |

The program deliberately substitutes five incorrect factors in 6.95. Replacing the operator at r by a scalar changes 34 predictions. Dropping the involution changes 53. Negating the symbol at d changes 78, negating it at the good primes changes 80 and switching the splitting type at 2 changes 197. These are expected discrepancies for the altered formulas. The original formulas have zero discrepancies.

## Additional arithmetic with SageMath

A single command runs the twist check, both descents and all ten input regenerations. It compares the two Selmer dimensions and verifies that each pair of points provides the lower bound.

```sh
sage -python -B verify/check_additional.py --sage
```

To inspect the inputs and outputs separately, run the following commands.

```sh
sage -python -B verify/sage_inputs.py
sage -python -B verify/check_ranks.py ranks-local.json
sage -python -B verify/selmer_own.py selmer-local.json
sage -python -B verify/twist19.py
```

The first command regenerates the seven Brandt files and three ray class files in temporary directories. It compares parsed JSON, including bases, ordering and class maps. Use `--only brandt` or `--only toric` for one family. The period sums for the four rows, at moduli 1 and 5 respectively, are (4, −8), (0, −64), (8, 0) and (16, −16). A change of basis or ordering in another SageMath version may require mathematical comparison even if the sums agree.

The second command runs with proof flags enabled. It requires SageMath with PARI, eclib and the elliptic-curve data for 19a1. The output path must be new. Omit the path to rerun without writing JSON. See the [saved results](verify/evidence/ranks.json). The script checks conductors, certifies number-field data, computes the local conditions in explicit 2-descents and checks that the two displayed images span dimension two. The 2-Selmer dimension is two and torsion is trivial in all six examples. Together these give rank two. It also checks the rational twist of 19a1 by 157 with mwrank.

The height determinants round to 1.894769, 3.629917, 1.187708, 0.346579, 10.576550 and 0.504954. These are numerical comparisons. The rank argument does not depend on rounding. For E1 the first point is three times another point, so the two independent points do not generate the full group. No general saturation assertion is made.

The third command provides a [separate 2-Selmer computation](verify/evidence/selmer.json). It constructs the norm kernel from certified S-unit groups, checks local square classes and verifies that the two listed points are independent in the Selmer group. Each local sample must span the required dimension. Both descents use SageMath and PARI. The fourth command checks the rational twist using mwrank and PARI and compares traces at good odd primes below 200.

## Rebuilding the PDFs

Use a separate copy. The following commands overwrite the PDFs and statement index in that copy. Tectonic needs a TeX resource bundle. With a populated cache the build can use `--only-cached`. The index and typesetting checks were tested with PyMuPDF 1.28.2 and pypdf 6.16.1.

```sh
tectonic --keep-logs --keep-intermediates reference/paper.tex
tectonic --keep-logs --keep-intermediates article/signed-law.tex
python -B reference/navigation.py
python -B verify/check_tables.py
```

Run the indexer once on a newly built reference. It uses `paper.aux`, collects the printed headings, fixes destinations that landed on an adjacent page, and creates the PDF outline and [statement index](reference/statements.csv). It verifies the internal links and compares both text and 96 dpi renderings before replacing the unindexed PDF. A change to the heading layout or number of statements can require an update to the indexer. The last command compares all 255 data cells in the printed Tables 3 and 6 with the table records.

The manifest covers the distributed files. Rebuilding can change PDF timestamps, fonts, layout or file identifiers. Use the original files for digest verification.
