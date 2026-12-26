# How to check the Main Theorem

This note accompanies [threshold22.pdf](threshold22.pdf): the bivariate Bernstein collocation matrix is a P-matrix if and only if the degree is at most 22. It lists one command for each part of the proof, what the command establishes, the expected last line of output and the measured running time on four cores. Theorem numbers are those of threshold22.pdf.

Use a fresh working copy. Run the reference commands from this directory. Require success and compare the mathematical output to the named files. Timing, progress and environment lines can differ. The separate verification below has its own working directory.

## Requirements

* Python 3.10 or later
* `python-flint` 0.9.0 and `numpy` (2.5.3 was used)
* `g++` 13 with C++20 and `libgmp-dev`
* For the degree-22 searches: an x86-64 processor. The packed kernel uses AVX-512 when the processor has it. Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`.

`degrees.py` needs only the Python standard library.

## Degrees 23 and above (Theorem 6)

| Command | Establishes | Time |
|---|---|---|
| `python3 deletions23.py` | The 131-point determinant in degree 23 is negative. Compare `deletions23.txt`. | 6 s |
| `python3 degrees.py` | Negative orbit determinants for degrees 24 to 39, the sixteen signs for degrees 40 to 55 and the 123 differences for degrees from 56. Compare `checks.txt`. Last line `PASS`. | 30 s |
| `python3 orbits.py` | Each whole orbit union for degrees 24 to 39 is a negative minor. Compare `orbits.txt`. | 1 s |
| `python3 independent.py` | A second calculation of the signs for degrees from 40. Compare `second.txt`. | under 1 min |

### Formal check in Lean

`lean/B23.lean` proves the degree-23 statement in Lean 4 with Mathlib: 131 distinct interior domain points whose principal submatrix has negative determinant. See `lean/README.md` for the statement, what is trusted and how to run it. It takes about five and a half minutes.

## Degrees up to 20 (Theorem 9 and Proposition 10)

| Command | Establishes | Time |
|---|---|---|
| `python3 diagonal.py` | Positive pivots for the diagonal multipliers in degrees 3 to 20, and the certificates that no multiplier exists in degrees 21 and 22. Compare `diagonal.txt`. | 41 s |

## Degree 21 (Theorem 11)

| Command | Establishes | Time |
|---|---|---|
| `python3 degree21.py --jobs 3` | All 13 cases and 5,043 leaves. Compare `degree21.txt`. Last line `PASS: 5043 leaves, every selection of the 190 interior labels`. | not measured on these machines |

## Degree 22 (Theorem 12)

The twenty classes are closed by four programs. Each replay regenerates its search from the six-bit words and requires an empty final list.

| Command | Classes | Time on 4 cores |
|---|---|---|
| `python3 forge22.py --workers 4` | 0, 1, 3, 7, 8, 9, 10, 11, 14, 24, 25, 28, 29, 56. Compare `forge22.txt`. | 30 min |
| `python3 forge_optimize.py --replay --account --workers 4` | 15 and 57, and the first part of the search for 27. Compare `forge_optimize.txt`. | 86 min |
| `python3 forge_tight.py --replay --workers 4` | 27. Compare `forge_tight.txt`. | 103 min |
| `python3 forge_centre.py --replay forge_centre-work --prefix --mask 31 --workers 4` | 31 | 77 min |
| `python3 forge_centre.py --replay forge_centre-work --prefix --mask 59 --workers 4` | 59 | 58 min |
| `python3 forge_centre.py --replay forge_centre-work --prefix --mask 63 --workers 4` | 63 | 6 hours 35 minutes on four processors; the ten pieces below took 7.6 hours in total |

The records for classes 31, 59 and 63 are in `forge_centre-work/`. The replay does not write there. `forge_centre.txt` records every replay that was run, with machine, source commit, start and end times and the final line of each.

### Class 63 in pieces

The class 63 search was divided among several machines, so its record is a tree of directories, and it can be replayed in the same pieces.

* `part63-0`, `part63-1` and `part63-2` each hold a consecutive slice of the starting list. The first command below regenerates the starting list from the six-bit word and checks that the three slices reassemble it in order.
* A record that was stopped before its list was empty has sub-directories `rest-0`, `rest-1`, … whose starting lists, concatenated in order, must equal the list the parent record left. The replay of the parent checks this and then replays each continuation. With `--shallow` it checks the equality and leaves the continuations to separate runs.

```sh
python3 forge_centre.py --replay forge_centre-work --prefix --only-prefix --mask 63 --workers 4
python3 forge_centre.py --replay forge_centre-work/part63-0 --mask 63 --workers 4
python3 forge_centre.py --replay forge_centre-work/part63-1 --shallow --mask 63 --workers 4
python3 forge_centre.py --replay forge_centre-work/part63-1/rest-0 --shallow --mask 63 --workers 4
python3 forge_centre.py --replay forge_centre-work/part63-1/rest-0/rest-0 --mask 63 --workers 4
```

and likewise for `part63-1/rest-0/rest-1`, `part63-1/rest-0/rest-2`, `part63-1/rest-1`, `part63-1/rest-2` and `part63-2`. Class 63 is closed only when the prefix check, both divided records and all seven undivided records pass.

`forge22.py` and `forge_optimize.py` also print counts that belong to results of the extended paper `degrees.pdf`. The Main Theorem uses only the fact that every search ends with nothing left open.

## Independent audit of the last three classes

| Command | Does |
|---|---|
| `python3 forge_centre_audit.py forge_centre-work --seed 7 --count 8 --limit 2000000 --workers 4` | For sampled records: rebuilds the quadratic form in integers, checks all leading principal minors, compares every Gram entry with its exact rational value and repeats the search with a scalar kernel that keeps no cache. |
| `python3 forge_centre_audit.py forge_centre-work --seed 5 --count 4 --least 4000000 --workers 4` | The same for records that reached the visit limit. |
| `python3 forge_centre_control.py 31 3 1` (also with 59 and 63) | Plants a failing word in three recorded cubes of the class and confirms that the search never discharges it. This is a control on the numerical pipeline and is not part of the proof. |

## What these checks do not establish

* The proofs of Theorems 11 and 12 have not been reviewed independently by another person.
* The reference replays used Intel Xeon processors and included a clang check of 14 classes. The separate word-63 run used AMD EPYC 9V74 with GCC 14.2.0. Shared inputs and software remain possible sources of correlated errors.
* The two floating-point kernels share their design, and the rounding bounds for them (Lemmas 14 and 15) are proved by hand in the paper.
* The audit covers 85 of 27,506 second-stage records.

## Additional verification of all twenty classes

The second implementation exhausted 17 classes directly and used its own partition for 31 and 59. See [kernel2](kernel2/README.md) for commands and the runs directory for archived results. For 63 the additional verifier is a variant with coordinate symmetry. Its 12,679,811,755 visits use different accounting from the reference total of 33,855,623,017. The reference total remains unchanged.

The following command checks printed numerical data, all 64 word assignments, the stage counts, direct logs, group identifiers and witness counts. It does not execute the search. The second command recomputes the order-131 determinant from the LaTeX bit masks by signed integer elimination, independently of Python-FLINT.

~~~sh
python3 -B audit_tables.py
python3 -B bareiss23.py
~~~

### Check the partition, symmetry and numerical receipts

Start from applications in a working copy on Linux. Allow several GiB of RAM to regenerate the plan. The optimized build targets Zen 4 and AVX-512 with GCC 14.2.0. Use the exact build for the historical receipt check. The ordered partition digest is stable even when gzip timestamps change.

~~~sh
cd kernel2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c zen63/inputs.sha256 --quiet
python3 -B plan.py 63
python3 -B crosscheck_cover.py
python3 -B zen63/checks/cover.py
bash zen63/build.sh
(cd zen63 && sha256sum -c evidence/build.sha256 --quiet)
python3 -B zen63/checks/ledger.py --read snapshot.json.gz --final > checked.txt
cmp checked.txt status.txt
~~~

The independent standard-library check reads the JSON stream, reconstructs all five coordinate permutations, checks the matrix entries and strict witnesses, and collapses sibling strings. The other checker also rebuilds the standard data, checks every owner and matches the stored orientations. The final ledger check reconstructs both direct LMI certificates and checks projection receipt consistency. The snapshot binds the results to a particular build. A different binary requires a fresh numerical run. Do not edit the binding to force a match.

### Regenerate numerical work from scratch

After building and generating the plan, use a new output directory. These commands take hours. The worker count must not exceed the available logical processors.

~~~sh
nice python3 -B zen63/solve.py --mode orbit --workers 4 --output fresh
python3 -B zen63/checks/ledger.py fresh --snapshot fresh.json.gz --final
~~~

Require 21,695 accounted groups in the solver and 9,628 of 9,628 numerical groups in the audit. The archived computation used separate queues for standard and recorded data. A rolling queue skipped completed jobs. The overlapping queue was stopped after the merged ledger had zero gaps. The snapshot contains one result per numerical key. The 12,067 wholly omitted groups are checked by the witness file. The row order in this file is the original plan order within each group.

For two slower checks, run the exact rational verifier on the standard Gram and the record with the highest total visit count. Check for zero violations in 47,895 upper-triangular entries per matrix.

~~~sh
mkdir -p grams
python3 -B exact_gram_check.py standard
python3 -B exact_gram_check.py record 63 1866
~~~

For a fresh numerical test of the largest retained group after building both kernels, run `python3 -B sample63.py` in kernel2. The test checks the Gram hash, task identifiers, zero residuals, visit counts and equality of both outputs. Compare [the recorded result](audits/sample63.txt).

Run `python3 -B compare_receipts.py` in kernel2 to compare snapshot.json.gz with overlap.json.gz. Only three timing fields may differ. The two ledgers share 7,410 receipts. The second ledger provides an overlapping check of 2,218 groups.

The class-63 proof uses no stored split guide. The archived receipts and summary tables are evidence of the computation. They cannot certify the projection calculations by themselves.

