"""Exact (rational) cross-check of kernel2 trace lines.

For each traced node with imposed columns S (in path order) the exact projected target block of
the enclosure, P = G_TT - G_TS G_SS^{-1} G_ST with G = Gram/2^48 (+ eta I), is computed with
flint fmpq_mat. Checks: (a) every node the kernel passed has 1/16 I - P > 0 exactly, both for G
and for G + eta I; (b) |B_kernel - P(G+eta I)| is small. Also counts nodes the kernel failed
although the exact test on G passes (allowed: the kernel is conservative).
usage: python3 -B check_exact.py gram.bin trace.txt [max_lines]
"""
import sys
import numpy as np
from fractions import Fraction
from flint import fmpq_mat, fmpq, fmpz

ETA = Fraction(1, 2 ** 29)


def load(path):
    G = np.fromfile(path, dtype='<i8').reshape(309, 309)
    return G


def schur(G, S, eta):
    T = [306, 307, 308]
    k = len(S)
    sc = fmpq(1, 2 ** 48)
    e = fmpq(ETA.numerator, ETA.denominator) if eta else fmpq(0)

    def g(i, j):
        v = fmpq(int(G[i, j])) * sc
        if i == j:
            v += e
        return v
    GTT = fmpq_mat([[g(i, j) for j in T] for i in T])
    if k == 0:
        return GTT
    GSS = fmpq_mat([[g(i, j) for j in S] for i in S])
    GST = fmpq_mat([[g(i, j) for j in T] for i in S])
    X = GSS.solve(GST)
    return GTT - GST.transpose() * X


def pd3(M):
    a = M[0, 0]
    m2 = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    m3 = M.det()
    return a > 0 and m2 > 0 and m3 > 0


def main():
    G = load(sys.argv[1])
    lim = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    n = bad = cons = 0
    worst = 0.0
    sixteenth = fmpq(1, 16)
    for line in open(sys.argv[2]):
        if not line.startswith('T '):
            continue
        head, tail = line.split('|')
        parts = head.split()
        verdict = int(parts[1])
        S = [int(x) for x in parts[2:]]
        Bk = [float.fromhex(x) for x in tail.split()]
        if len(S) != len(set(S)) or any(not (0 <= c < 306) for c in S):
            print('bad path', S); bad += 1; continue
        if len(set(c % 153 for c in S)) != len(S):
            print('label imposed twice', S); bad += 1; continue
        P1 = schur(G, S, True)
        P0 = schur(G, S, False)
        I16 = fmpq_mat([[sixteenth if i == j else 0 for j in range(3)] for i in range(3)])
        ok1 = pd3(I16 - P1)
        ok0 = pd3(I16 - P0)
        idx = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
        for (i, j), b in zip(idx, Bk):
            p = P1[i, j]
            dif = abs(Fraction(b) - Fraction(int(p.p), int(p.q)))
            worst = max(worst, float(dif))
        if verdict == 1 and not (ok1 and ok0):
            print('UNSOUND PASS', S); bad += 1
        if verdict == 0 and ok0:
            cons += 1
        n += 1
        if n >= lim:
            break
    print('checked', n, 'nodes; unsound passes', bad, '; conservative fails', cons,
          '; max |B_kernel - P_exact(G+eta)|', worst)
    return bad


if __name__ == '__main__':
    sys.exit(1 if main() else 0)
