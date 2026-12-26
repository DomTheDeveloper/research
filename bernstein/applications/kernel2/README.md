# kernel2: a second, independent implementation of the degree-22 search

Written on 25 December 2026 by an AI agent working from the paper and the notes (threshold22.tex Section 5, degrees.tex appendix, CENTRE.md, NEXT.md, VERIFY22.md), without opening the reference kernels (`forge_tight.cpp`, `forge22.cpp`, `forge_optimize.cpp`) or the bodies of the reference search functions. `NOTES.md` lists every repository file and line range that was read; the disclosed overlaps are in `REPORT.md` section 2. `SPEC.md` restates the proof obligations and contains the rounding analysis. This is model output and has not been reviewed by a person.

## Status

| Classes | Result |
|---|---|
| 0, 1, 3, 7, 8, 9, 10, 11, 14, 24, 25, 27, 28, 29, 56, 15, 57 | Exhausted directly from the root cube of the class with the standard data. Classes 15 and 57 were exhausted directly, without the reflection argument. Logs: `logs/direct.log`, `logs/next.log`, `runs/direct*/log.txt`. |
| 31, 59 | Fully re-verified. The covering of the root is built independently (`plan.py`, an explicit decision tree whose leaves partition the root, with an exact volume check). Each leaf is certified with the standard data or with a recorded second-stage certificate, whose K is rebuilt and checked exactly by this code. Results: `runs/class31/`, `runs/class59/`. |
| 63 | Complete with a modified kernel and coordinate symmetry. All 9,628 numerical groups closed. The unmodified direct class-63 ledger is separate. See [instructions](../VERIFY22.md) and [totals](status.txt). |

No discrepancy was found with the recorded searches. Visit counts differ from the reference because the branching rule is different.

## Rerun

From this directory, with Python 3, numpy, python-flint and g++ (C++20):

```bash
g++ -std=c++20 -O3 -march=native -ffp-contract=off -pthread kernel2.cpp -o kernel2m
```

```bash
mkdir -p grams && python3 -B driver2.py fresh0 --gram G0.bin --word 0 --budget 2000000
```

The second command should end with `EXHAUSTED visits=6677 tasks=1 maxdepth=56 failed=0 aborted=0`, the class-0 line of `logs/direct.log`. This was checked from a clean copy of this directory. `G0.bin` is the standard Gram enclosure; `python3 -B data2.py` recomputes it as `G0.npy`. In a disposable copy, first move the supplied `runs` directory to `archived-runs` so that the driver cannot resume from the completed receipts. For classes 31, 59 and 63, run `python3 -B plan.py K` and then `python3 -B run_class.py K`. The plans (about 40 MB) are not archived; `plan.py` regenerates them. Use a fresh working directory for reruns. The historical queue launchers are omitted. Word 63 in run_class.py requests the original direct computation. The separate symmetry check uses zen63/solve.py.
