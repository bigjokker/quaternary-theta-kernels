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

## All standard-library tests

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

## Additional arithmetic with SageMath

```sh
sage -python -B verify/sage_inputs.py
sage -python -B verify/check_ranks.py ranks-local.json
```

The first command regenerates the seven Brandt files and three ray class files in temporary directories. It compares parsed JSON, including bases, ordering and class maps. Use `--only brandt` or `--only toric` for one family. The period sums for the four rows, at moduli 1 and 5 respectively, are (4, −8), (0, −64), (8, 0) and (16, −16). A change of basis or ordering in another SageMath version may require mathematical comparison even if the sums agree.

The second command runs with proof flags enabled. It requires SageMath with PARI, eclib and the elliptic-curve data for 19a1. The output path must be new. Omit the path to rerun without writing JSON. See the [saved results](verify/evidence/ranks.json). The script checks conductors, certifies number-field data, computes the local conditions in explicit 2-descents and checks that the two displayed images span dimension two. The 2-Selmer dimension is two and torsion is trivial in all six examples. Together these give rank two. It also checks the rational twist of 19a1 by 157 with mwrank.

The height determinants round to 1.894769, 3.629917, 1.187708, 0.346579, 10.576550 and 0.504954. These are numerical comparisons. The rank argument does not depend on rounding. For E1 the first point is three times another point, so the two independent points do not generate the full group. No general saturation assertion is made.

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
