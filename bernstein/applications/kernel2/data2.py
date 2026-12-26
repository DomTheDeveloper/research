"""kernel2: exact data, multipliers, definiteness check and Gram enclosure (own code).

Everything here is written from the mathematics in threshold22.tex, Section 5.
Only the file layouts were taken from the reference drivers (see NOTES.md).
"""
import json, gzip, os, sys
from math import comb
from itertools import permutations
import numpy as np
from flint import fmpz_mat, fmpq_mat, arb_mat, arb, ctx, fmpz

import os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..') + os.sep  # applications/ of the archive
DEG = 22
P = [(i, j, DEG - i - j) for i in range(1, DEG - 1) for j in range(1, DEG - i)]
assert len(P) == 210
IDX = {p: k for k, p in enumerate(P)}


def fail(msg):
    raise ArithmeticError('kernel2 check failed: ' + msg)


def label_order():
    """C' = K2 (minimum coordinate >= 2) in the order used by the cube strings."""
    lead = []
    for t in [(5, 5, 12), (6, 6, 10), (4, 9, 9), (7, 7, 8), (4, 4, 14)]:
        lead += [IDX[u] for u in sorted(set(permutations(t)))]
    rest3 = [k for k, p in enumerate(P) if min(p) >= 3 and k not in lead]
    two = [k for k, p in enumerate(P) if min(p) == 2]
    C = lead + rest3 + two
    if len(C) != 153 or len(set(C)) != 153:
        fail('label order')
    return C


C = label_order()
OUTER = [k for k, p in enumerate(P) if min(p) == 1]
assert len(OUTER) == 57 and sorted(C + OUTER) == list(range(210))
# the six distinguished labels: a3,a2,a1 = perms of (5,5,12) with 12 in position 3,2,1
assert [P[k] for k in C[:6]] == [(5, 5, 12), (5, 12, 5), (12, 5, 5), (6, 6, 10), (6, 10, 6), (10, 6, 6)]


def exact_A():
    # A = 22^22 M_22 restricted to interior labels: A[p][q] = binom(22;q) p^q (rows p, cols q)
    return [[comb(DEG, i) * comb(DEG - i, j) * x ** i * y ** j * z ** k for (i, j, k) in P] for (x, y, z) in P]


A_INT = exact_A()
A = fmpz_mat(A_INT)
_w, _U, _om = json.load(open(R + 'forge22.json'))
W_INT, U_INT, OMEGA = _w, _U, _om
_E, _F = json.load(open(R + 'forge_centre_scales.json'))
SCALE_ABSENT, SCALE_PRESENT = _E, _F
if not (len(W_INT) == 210 and len(U_INT) == 210 and len(OMEGA) == 153 and all(len(r) == 3 for r in U_INT)):
    fail('data shapes')
if not (all(type(v) == int and v > 0 for v in W_INT + OMEGA + _E + _F) and all(type(v) == int for r in U_INT for v in r)):
    fail('data types/signs')
UZ = fmpz_mat(U_INT)
A22 = 22 ** 22


def diagmat(v):
    D = fmpz_mat(len(v), len(v))
    for i, x in enumerate(v):
        D[i, i] = x
    return D


# ---------------------------------------------------------------- definiteness
def is_pd(M):
    """Rigorous test that the symmetric integer matrix M (fmpz_mat) is positive definite.

    Own implementation of the congruence argument: choose a power-of-two diagonal T so that
    S = T M T has diagonal entries of comparable size, take Z = round(2^52 inv(chol(S~))) from a
    floating Cholesky factor of the normalised matrix, and verify in exact integers that Z S Z^T is
    strictly diagonally dominant with positive diagonal. Then Z S Z^T > 0 (Gershgorin), Z is
    invertible (a kernel vector of Z^T would give a zero quadratic form), so S > 0 and M > 0.
    Returns False when the certificate cannot be produced (this never proves anything).
    """
    n = M.nrows()
    ent = [[int(M[i, j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        if ent[i][i] <= 0:
            return False
        for j in range(i):
            if ent[i][j] != ent[j][i]:
                fail('asymmetric matrix')
    bl = [ent[i][i].bit_length() for i in range(n)]
    top = max(bl)
    f = [(top - b) // 2 for b in bl]  # S_ij = M_ij 2^(f_i+f_j): diagonals within a factor 4 of 2^top
    S = [[ent[i][j] << (f[i] + f[j]) for j in range(n)] for i in range(n)]
    sh = top - 60
    Sf = np.array([[float(S[i][j] >> sh) if sh > 0 else float(S[i][j]) for j in range(n)] for i in range(n)])
    try:
        L = np.linalg.cholesky(Sf)
    except np.linalg.LinAlgError:
        return False
    Li = np.linalg.inv(L)
    scale = 2.0 ** 52 / np.max(np.abs(Li))
    Z = fmpz_mat([[int(round(x * scale)) for x in row] for row in Li])
    SZ = fmpz_mat(S)
    G = Z * SZ * Z.transpose()
    for i in range(n):
        row = [int(G[i, j]) for j in range(n)]
        d = row[i]
        if d <= 0 or 2 * d <= sum(abs(x) for x in row):
            return False
    return True


def check_omega():
    """A[C'] diag(omega) + diag(omega) A[C']^T > 0 (the certificate that all minors on C' are positive)."""
    AC = fmpz_mat([[A_INT[i][j] for j in C] for i in C])
    D = diagmat(OMEGA)
    T = AC * D
    return is_pd(T + T.transpose())


# ---------------------------------------------------------------- multipliers
def standard_dr():
    d = [10 ** 21 * W_INT[j] for j in range(210)]
    return d, {}, A22


def record_dr(pattern, q, p, sq):
    """Integer data (d, r, s) of a second-stage record, with every sign condition of Theorem cert."""
    if len(pattern) != 153 or not set(pattern) <= set('01*'):
        fail('pattern')
    fixed = [(C[i], ch) for i, ch in enumerate(pattern) if ch != '*']
    if len(q) != 210 or len(p) != len(fixed) or not all(type(v) == int for v in list(q) + list(p) + [sq]):
        fail('record shape')
    if any(q[j] < 0 for j in OUTER):
        fail('d_j < 0 outside C\'')
    if any(v < 0 for v in p):
        fail('r_j < 0')
    d = [q[j] * W_INT[j] * 10 ** 21 for j in range(210)]
    r = {}
    for (j, ch), v in zip(fixed, p):
        r[j] = (ch, v * (SCALE_ABSENT[j] if ch == '0' else SCALE_PRESENT[j]))
    return d, r, sq * A22


def build_H(d, r):
    T = A * diagmat(d)
    H = T + T.transpose()
    Rabs = fmpz_mat(210, 210)
    Rpre = fmpz_mat(210, 210)
    for j, (ch, v) in r.items():
        if ch == '0':
            Rabs[j, j] = v
        else:
            Rpre[j, j] = v
    return H + Rabs + A * Rpre * A.transpose()


def build_K(d, r, s):
    if s <= 0:
        fail('s must be positive')
    return build_H(d, r) + UZ * UZ.transpose() * s


# ---------------------------------------------------------------- Gram enclosure
MARGIN = 320
SC = 2 ** 48


def gram(K, s, prec=160, plant=None):
    """Integer matrix G (309x309, scale 2^48) with G >= Theta, Theta the exact Gram matrix of
    the 306 normalised constraint vectors (22^22 e_j, A_j, j in C', normalised to unit length in
    the inner product y^T K^{-1} z) and the three targets sqrt(s)/4 u_k.
    Rigour: arb ball arithmetic. Each entry h_ij is an integer with |2^48 Theta_ij - h_ij| < 1
    (checked on the ball), then MARGIN units are added to the diagonal. G - Theta then has diagonal
    > MARGIN-1 >= 319 units and 308 off-diagonal entries of modulus < 1 unit per row: strictly
    diagonally dominant, hence positive definite.

    plant = (x, factor, zero_others) is only for the controls: target 0 is replaced by
    lambda*K x with lambda chosen so that its squared length is factor/16 (x an integer vector),
    and if zero_others the targets 1, 2 are replaced by zero vectors.
    """
    ctx.prec = prec
    V = fmpz_mat([[A22 * int(i == j) for j in C] + [A_INT[i][j] for j in C] + [U_INT[i][k] for k in range(3)]
                  for i in range(210)])
    Ki = arb_mat(K).inv()
    Q = arb_mat(V.transpose()) * (Ki * arb_mat(V))
    D = [Q[i, i].rsqrt() for i in range(306)] + [(arb(s).sqrt()) / 4] * 3
    over = {}
    if plant is not None:
        x, factor, zero_others = plant
        X = fmpz_mat([[v] for v in x])
        xKx = int((X.transpose() * K * X)[0, 0])
        if xKx <= 0:
            fail('planted vector')
        Vx = V.transpose() * X                      # v_a^T x, exact integers
        lam = (arb(factor) / (16 * arb(xKx))).sqrt()
        for a in range(309):                        # normalised entries <v_a/|v_a|, lam K x>
            over[(min(a, 306), max(a, 306))] = arb(int(Vx[a, 0])) * lam * D[a]
        over[(306, 306)] = arb(factor) / 16
        if zero_others:
            for a in range(309):
                for t in (307, 308):
                    over[(min(a, t), max(a, t))] = arb(0)
    G = np.zeros((309, 309), dtype=np.int64)
    two48 = arb(SC)
    for i in range(309):
        for j in range(i, 309):
            if (i, j) in over:
                v = over[(i, j)] * two48
            else:
                v = Q[i, j] * D[i] * D[j] * two48
            h = int(round(float(v.mid())))
            if not (abs(v - h) < 1):
                fail('Gram entry not within one unit (%d,%d)' % (i, j))
            G[i, j] = h
            G[j, i] = h
    for i in range(309):
        G[i, i] += MARGIN
    # bounds used by the rounding analysis of the kernel (NOTES.md, section Kernel)
    for i in range(309):
        lim = int(1.01 * SC) if i < 306 else int(0.32 * SC)
        if not (0 < G[i, i] < lim):
            fail('diagonal bound at %d' % i)
    if np.max(np.abs(G)) >= int(1.01 * SC):
        fail('entry bound')
    return G


def cube_strings_root(word):
    """Cube string (153 chars over 0,1,*) fixing the six distinguished labels by the word."""
    return ''.join('1' if (word >> i) & 1 else '0' for i in range(6)) + '*' * 147


def representatives():
    """Orbit representatives of six-bit words under coordinate permutations (own computation)."""
    six = C[:6]
    pos = {k: i for i, k in enumerate(six)}
    moves = []
    for g in permutations(range(3)):
        moves.append([pos[IDX[tuple(P[k][g[t]] for t in range(3))]] for k in six])
    orb = {}
    for m in range(64):
        imgs = set()
        for mv in moves:
            imgs.add(sum(((m >> i) & 1) << mv[i] for i in range(6)))
        orb[m] = min(imgs)
    return sorted(set(orb.values())), orb, moves


if __name__ == '__main__':
    import time
    reps, orb, moves = representatives()
    print('representatives', reps, len(reps))
    t = time.time()
    print('omega certificate', check_omega(), time.time() - t)
    d, r, s = standard_dr()
    K0 = build_K(d, r, s)
    t = time.time()
    print('K0 pd', is_pd(K0), time.time() - t)
    t = time.time()
    G0 = gram(K0, s)
    print('gram', time.time() - t)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'G0.npy'), G0)
