"""Exact (no ball arithmetic) verification of a Gram enclosure file, for the standard K or a record.

Checks |2^48 Theta_ij - h_ij| < 1 for every entry, where h_ij = G_ij minus the diagonal margin,
using only exact rationals: Q = V^T K^{-1} V exactly (flint fmpq_mat solve), and for constraint a,
b: Theta_ab = Q_ab / sqrt(Q_aa Q_bb); targets t: Theta_at = Q_at (sqrt(s)/4) / sqrt(Q_aa),
Theta_tt' = s/16 Q_tt'. Each inequality lo < x/sqrt(y) < hi is decided by comparing squares with
signs, all in exact rational arithmetic.
usage: python3 -B exact_gram_check.py standard | record K INDEX
"""
import sys, time
import numpy as np
from flint import fmpz_mat, fmpq_mat, fmpq
import data2, records


def within(num, den2, h):
    """|2^48 num/sqrt(den2) - h| < 1 exactly, den2 > 0 rational, num rational."""
    # equivalent: (h-1) < 2^48 num / sqrt(den2) < (h+1)
    x = num * 2 ** 48
    for bound, side in ((h - 1, 'lo'), (h + 1, 'hi')):
        # compare x / sqrt(den2) with bound
        b = fmpq(bound)
        if side == 'lo':
            # need x/sqrt(d) > b
            if b < 0 and x >= 0:
                continue
            if b >= 0 and x <= 0:
                return False
            if b >= 0:      # both positive: x^2 > b^2 d
                if not (x * x > b * b * den2):
                    return False
            else:           # both negative: x^2 < b^2 d
                if not (x * x < b * b * den2):
                    return False
        else:
            if b > 0 and x <= 0:
                continue
            if b <= 0 and x >= 0:
                return False
            if b > 0:
                if not (x * x < b * b * den2):
                    return False
            else:
                if not (x * x > b * b * den2):
                    return False
    return True


def check(K, s, G):
    t = time.time()
    V = fmpz_mat([[data2.A22 * int(i == j) for j in data2.C] + [data2.A_INT[i][j] for j in data2.C] +
                  [data2.U_INT[i][k] for k in range(3)] for i in range(210)])
    X = K.solve(V)                     # exact rationals, K X = V
    Q = fmpq_mat(V.transpose()) * X
    print('exact solve and product %.0fs' % (time.time() - t), flush=True)
    bad = 0
    s16 = fmpq(s, 16)
    for i in range(309):
        for j in range(i, 309):
            h = int(G[i, j]) - (data2.MARGIN if i == j else 0)
            if i < 306 and j < 306:
                num, den2 = Q[i, j], Q[i, i] * Q[j, j]
            elif i < 306:
                num, den2 = Q[i, j], Q[i, i] * 16 / fmpq(s)      # Q_it sqrt(s)/4 / sqrt(Q_ii)
            else:
                num, den2 = Q[i, j] * s16, fmpq(1)
            if not within(num, den2, h):
                bad += 1
    print('entries checked %d, violations %d (%.0fs)' % (309 * 310 // 2, bad, time.time() - t), flush=True)
    return bad


if __name__ == '__main__':
    if sys.argv[1] == 'standard':
        d, r, s = data2.standard_dr()
        K = data2.build_K(d, r, s)
        G = np.fromfile('G0.bin', dtype='<i8').reshape(309, 309)
        print('standard Gram G0.bin')
    else:
        k, idx = int(sys.argv[2]), int(sys.argv[3])
        cube, rec, v, n = records.b_records(k)[idx]
        kind, K, s = records.build_record(cube, rec)
        path = 'grams/exactcheck_%d_%d.bin' % (k, idx)
        records.gram_file(cube, rec, path)
        G = np.fromfile(path, dtype='<i8').reshape(309, 309)
        print('record', k, idx)
    sys.exit(1 if check(K, s, G) else 0)
