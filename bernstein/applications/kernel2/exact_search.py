"""Slow search with EXACT tests (pure Python + python-flint), for cross-checks on small cubes.

Every node verdict is exact: with G the integer Gram enclosure (scale 2^48) and S the constraint
columns fixed at the node, the projected target block P = G_TT - G_TS G_SS^{-1} G_ST is computed
in rational arithmetic and the node is discharged iff 2^48/16 I - P is positive definite
(Sylvester, exact). No floating-point rounding enters any verdict, so an exhausted exact search
needs no rounding analysis at all. Branching uses floating point (numpy) only to choose labels,
with the same rule as kernel2 (variant 8).
usage: python3 -B exact_search.py gram.bin CUBE [max_nodes]
"""
import sys, time
import numpy as np
from flint import fmpz_mat, fmpq_mat, fmpq

NL = 153
T = [306, 307, 308]


class Exact:
    def __init__(self, path):
        self.Gi = np.fromfile(path, dtype='<i8').reshape(309, 309)
        self.Gf = self.Gi.astype(float) / 2.0 ** 48
        self.Gz = fmpz_mat([[int(v) for v in row] for row in self.Gi])
        self.tests = 0

    def exact_pass(self, S):
        self.tests += 1
        Gz = self.Gz
        GTT = fmpq_mat([[Gz[i, j] for j in T] for i in T])
        if S:
            GSS = fmpz_mat([[Gz[i, j] for j in S] for i in S])
            GST = fmpz_mat([[Gz[i, j] for j in T] for i in S])
            X = GSS.solve(GST)                       # exact rational
            P = GTT - fmpq_mat(GST).transpose() * X
        else:
            P = GTT
        q = fmpq(2 ** 48, 16)
        M = fmpq_mat([[(q if i == j else 0) - P[i, j] for j in range(3)] for i in range(3)])
        return M[0, 0] > 0 and M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0] > 0 and M.det() > 0

    def heuristic(self, S, flags):
        G = self.Gf
        if S:
            A = G[np.ix_(S, S)]
            X = np.linalg.solve(A, G[S, :])
            R = G - G[:, S] @ X
        else:
            R = G
        B = R[np.ix_(T, T)]
        lam, V = np.linalg.eigh(B)
        w = np.maximum(0.0, lam - 0.0625) + 1e-7
        d = np.maximum(np.diag(R), 1e-12)
        t = R[:, T]
        pr = t @ V
        gain = (pr * pr * w).sum(1) / d
        best, bk = -1e300, -1
        for k in range(NL):
            if flags[k] >= 0:
                continue
            cl = []
            for j in (k, NL + k):
                b = t[j]
                X3 = 0.0625 * np.eye(3) - B + np.outer(b, b) / d[j] - 1e-12 * np.eye(3)
                cl.append(X3[0, 0] > 0 and np.linalg.det(X3[:2, :2]) > 0 and np.linalg.det(X3) > 0)
            if cl[0] and cl[1]:
                s = 4e300
            elif cl[0]:
                s = 1e200 + gain[NL + k]
            elif cl[1]:
                s = 1e200 + gain[k]
            else:
                s = np.sqrt(gain[k]) + np.sqrt(gain[NL + k])
            if s > best:
                best, bk = s, k
        return bk

    def search(self, cube, max_nodes=10 ** 9):
        flags = [-1 if ch == '*' else int(ch) for ch in cube]
        S0 = [k if ch == '0' else NL + k for k, ch in enumerate(cube) if ch != '*']
        stack = [S0]
        nodes = 0
        undecided = []
        while stack:
            S = stack.pop()
            nodes += 1
            if nodes > max_nodes:
                return nodes, 'budget', undecided
            if self.exact_pass(S):
                continue
            fl = [-1] * NL
            for c in S:
                fl[c % NL] = 0 if c < NL else 1
            if all(f >= 0 for f in fl):
                undecided.append(S)
                continue
            k = self.heuristic(S, fl)
            stack.append(S + [NL + k])
            stack.append(S + [k])
        return nodes, 'exhausted' if not undecided else 'undecided-words', undecided


if __name__ == '__main__':
    E = Exact(sys.argv[1])
    t = time.time()
    n, st, und = E.search(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9)
    print('exact search: nodes %d status %s undecided %d time %.0fs' % (n, st, len(und), time.time() - t))
