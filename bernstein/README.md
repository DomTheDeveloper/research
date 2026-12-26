# The bivariate Bernstein collocation matrix is a P-matrix exactly through degree 22

**Dominic Dabish · San Diego State University · 26 December 2026 · Version 1.1.0**

[Read the paper](applications/threshold22.pdf) · [LaTeX source](applications/threshold22.tex) · [Verification commands](applications/VERIFY22.md) · [Referee guide](applications/REVIEW_GUIDE.md)

For the bivariate Bernstein basis evaluated on the domain points of a triangle, the paper establishes that every principal minor is positive exactly in degrees 1 through 22. It exhibits a negative principal minor in every degree from 23 onward. The original Lai–Schumaker nonsingularity question remains open above degree 22. Negative determinants are nonzero.

This is a computer-assisted proof. AI tools contributed to the mathematics, software, drafting and checks. Independent human review is still needed. Only the degree-23 example has a Lean formalization.

## Changes in version 1.1.0

The revised 18-page paper places the problem in its historical context, cites 19 sources, gives a discrete obstacle application from the companion, and makes the rounding estimates more explicit. The threshold, witness data and reference verification programs are unchanged. The supplementary kernel has a C++ object construction issue. Section 7 explains why the main proof does not use that implementation. The companion is unchanged and should be read with that qualification.

[Revision checks and limitations](applications/audits/REVISION_1_1.md)

## Citation and reuse

Dominic Dabish (2026). *The bivariate Bernstein collocation matrix is a P-matrix exactly through degree 22*. [Revised preprint, version 1.1.0](https://github.com/DomTheDeveloper/research/releases/tag/v1.1.0). [Zenodo series](https://doi.org/10.5281/zenodo.25660038) · [Original preprint, version 1.0.0](https://doi.org/10.5281/zenodo.25660039)

The papers and data are available under CC BY 4.0. The software is available under MIT. See [licensing and attribution](LICENSE.md).

## What to check

| Result | Evidence |
|---|---|
| Degrees 1–20 | Positive diagonal multipliers, checked by integer inequalities |
| Degree 21 | 13 cases, 5,043 leaves and a GMP verifier |
| Degree 22 | 20 symmetry representatives, integer certificates, ball enclosures and floating-point elimination with explicit error bounds |
| Degree 23 | An order-131 witness, two integer determinant checks and a [Lean development](applications/lean/README.md) |
| Degrees 24–39 | Sixteen exact orbit determinants |
| Degrees 40–55 and 56 onward | Complementary minors and exact polynomial signs, checked by two implementations |

The [second implementation](applications/kernel2/README.md) checked 19 representatives. For word 63 a [modified verifier](applications/kernel2/zen63/README.md) accounted for all 21,695 groups. Coordinate permutations discharged 12,067 groups in full. The remaining 9,628 required numerical work. See the [audit totals](applications/kernel2/status.txt). This additional check shares certificate inputs with the main proof.

## Start here

Run these commands from the `bernstein/` directory. The release ZIP and the repository both use that directory for this project.

Use Linux, Python 3.10 or later, NumPy and python-flint. The degree-21 verifier also requires a C++ compiler and GMP headers. Run commands in a fresh copy. The checksum command assumes GNU coreutils.

~~~sh
sha256sum --quiet -c SHA256SUMS
cd applications
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B audit_tables.py
python3 -B bareiss23.py
~~~

The first Python command cross-checks the printed tables and recorded counts. The second reads the printed degree-23 masks and evaluates the determinant directly. See [VERIFY22.md](applications/VERIFY22.md) for the long computations, platform requirements and how to repeat the projections. Receipts alone cannot establish the projection inequalities.

From `bernstein/` in a fresh copy, use `bash verify.sh tables` for the printed figures or `bash verify.sh exact` for the integer computations through degree 21 and from degree 23 onward. The default worker count is four. Set `WORKERS` to change it. The degree-22 modes have different costs and requirements.

| Command | Scope |
|---|---|
| `bash verify.sh ledger` | Rebuild the recorded Zen 4 executables, check coverage and compare the word-63 receipts with the archive |
| `bash verify.sh orbit` | Recompute the symmetry-reduced word-63 search from scratch |
| `bash verify.sh reference22` | Run the original degree-22 programs on all 20 representatives |

Read the verification instructions first. The last two commands can take hours. Run them in separate working copies. The script checks the SHA-256 manifest before each run.

## Files

- [Checks and limitations](applications/audits/RELEASE_CHECKS.md) records the checks for version 1.0.0.
- [Extended manuscript](applications/degrees.pdf) and [its source](applications/degrees.tex) provide background. The verification material in this distribution covers the threshold theorem. It does not include the separate research archives for the companion's additional results.
- [CITATION.cff](CITATION.cff) supplies citation metadata. Cite the version used.

To rebuild either manuscript, copy its .tex file to a clean directory and run XeLaTeX three times with the same filename. The mathematical content can be checked without AI tools.

