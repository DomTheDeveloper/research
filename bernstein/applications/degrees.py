"""Exact checks for Negative principal minors. Python 3.9+, standard library."""
import json
from itertools import permutations
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def det(A):
    """Fraction-free Gaussian elimination with signed row swaps."""
    B = [row[:] for row in A]
    n = len(B)
    check(n and all(len(row) == n for row in B))
    sign = old = 1
    for k in range(n-1):
        if not B[k][k]:
            j = next((i for i in range(k+1, n) if B[i][k]), None)
            if j is None:
                return 0
            B[j], B[k] = B[k], B[j]
            sign = -sign
        R = B[k]
        for row in B[k+1:]:
            for j in range(k+1, n):
                row[j], rem = divmod(row[j]*R[k] - row[k]*R[j], old)
                check(rem == 0)
        old = R[k]
    return sign*B[-1][-1]


def negative_differences(values):
    """Require strict negativity of the first entry at every level."""
    while True:
        check(values[0] < 0)
        if len(values) == 1:
            return values[0]
        values = [b-a for a, b in zip(values, values[1:])]


def orbits():
    data = json.loads((HERE / "orbits.json").read_text())
    for d in range(24, 40):
        reps = [(i, j, d-i-j) for i, j in data[str(d)]]
        check(len(set(reps)) == len(reps) and all(0 < i <= j <= k for i,j,k in reps))
        sets = [set(permutations(p)) for p in reps]
        size = sum(map(len, sets))
        check(size <= 351)
        T = [[sum(a**i*b**j*c**k for i,j,k in Q) for Q in sets] for a,b,c in reps]
        D = det(T)
        check(D < 0)
        print(f"d={d} orbits={len(reps)} points={size} det(T)<0 bits={D.bit_length()}")


def labels(name, m, n, degree):
    P = [tuple(p) for p in json.loads((HERE / name).read_text())]
    check(len(P) == len(set(P)) == n)
    check(all(0 < min(i,j) and i+j <= m+2 for i,j in P))
    check(sum(i+j-2 for i,j in P) == degree)
    return P


def inverse_minor(P, m, d):
    """Compute the transpose of H, truncating only above requested powers."""
    U, V = map(max, zip(*P))
    A = []
    for a,b in P:
        factors = ([(k,d-k,-k) for k in range(1,a)] +
                   [(k,-k,d-k) for k in range(1,b)] +
                   [(k,d-k,d-k) for k in range(a+b+1,m+3)])
        check(len(factors) == m)
        F = [[0]*V for _ in range(U)]
        F[0][0] = 1
        for c,x,y in factors:
            for i in reversed(range(U)):
                for j in reversed(range(V)):
                    F[i][j] = (c*F[i][j] + (x*F[i-1][j] if i else 0)
                               + (y*F[i][j-1] if j else 0))
        A.append([F[i-1][j-1] for i,j in P])
    return det(A)


def corner():
    P = labels("bridge.json", 37, 26, 243)
    for d in range(40, 56):
        check(inverse_minor(P, 37, d) < 0)
    print("d=40..55 all 16 determinants of order 26 strictly negative")
    P = labels("tail.json", 30, 15, 122)
    D = negative_differences([inverse_minor(P, 30, d) for d in range(56, 56+123)])
    print("d>=56 all 123 initial differences strictly negative, final bits", D.bit_length())


def compact():
    v = [7,8,6,8,9,0,9,13,6,2,6,11,11,7,4,6,11,6]
    K, L = 1600000000, 1599999972
    w = [28-i-t for i,t in enumerate(v, 1)]
    D = sum(w)
    check(D == 203 and min(w) == 0 and min(v) == 0)
    A = [[i**j * (K+t)**s for j,s in enumerate(v, 1)] for i,t in enumerate(v, 1)]
    B = det(A)
    check(B < 0)
    def value(l):
        return det([[x*(l+t)**s for x,s in zip(row,w)] for row,t in zip(A,w)])
    last = negative_differences([value(L+t) for t in range(D+1)])
    check(last == factorial(D)*B)
    print("planar order 18 det<0, bits", B.bit_length())
    print("d>=", K+L+28, "all", D+1, "initial differences strictly negative")


    # The edge limit after positive diagonal scalings.
    Q = 800000000
    C = [[i**j * (Q+1)**(s*t) * Q**((13-t)*s)
          for j,s in enumerate(v,1)] for i,t in enumerate(v,1)]
    check(det(C) < 0)
    for i in (0,1):
        for j in (0,1):
            # Cofactor (j,i) divided by det(C) gives inverse entry (i,j).
            minor = [row[:i]+row[i+1:] for row in C[:j]+C[j+1:]]
            check(det(minor) > 0)
    print("edge limit det<0, all four unsigned deletion determinants positive")


if __name__ == "__main__":
    orbits()
    corner()
    compact()
    print("PASS")
