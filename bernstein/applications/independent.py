#!/usr/bin/env python3
"""Independent exact sign proof for the two complementary Bernstein minors.

Run in Python 3.10+ with python-flint (tested with 0.9.0). No search,
coefficient recurrence from the original certificate, or inexact arithmetic
is used. Input files bridge.json and tail.json are adjacent to this script.

Let the full index set be {(a,b): a,b>=1, a+b<=m+2}. With r=i-1,s=j-1,
put A[(a,b),(i,j)]=a^r b^s (d-a-b)^(m-r-s). This removes only positive
row and column factors from the collocation matrix for d>=m+3.

The full determinant is positive. In total degree order, evaluation of
binom(X-1,k)binom(Y-1,l) is unit lower triangular, and the monomial
transition has positive diagonal 1/(k!l!). Transition from the columns
X^r Y^s (d-X-Y)^(m-r-s) to monomials has diagonal d^(m-r-s).
By Jacobi, the desired sign is therefore that of the inverse minor on
the omitted points. We compute m! d^m A^{-1} by binomial inversion
followed by an inverse change of variables.
"""
from json import loads
from math import comb, factorial
from pathlib import Path

from flint import fmpz_mat, fmpz_poly

HERE = Path(__file__).resolve().parent


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def points(name, m, count):
    raw = loads((HERE / name).read_text(encoding="utf-8"))
    check(all(len(q) == 2 and all(type(x) is int for x in q) for q in raw),
          "each index must be an integer pair")
    p = [tuple(q) for q in raw]
    check(len(p) == len(set(p)) == count, "incorrect or repeated indices")
    check(all(min(a, b) >= 1 and a + b <= m + 2 for a, b in p), "index out of range")
    return p


def inverse_minor(m, holes):
    """Return the polynomial minor before determinant evaluation.

    Binomial inversion makes the Newton coefficient at (k,l) of the
    cardinal interpolant for the point (a,b) equal to
      (-1)^(k+l-a-b+2) binom(k,a-1) binom(l,b-1).
    Only k+l<=m is required, since the grid is a lower set.
    """
    n = max(max(p) for p in holes)
    fact = [factorial(i) for i in range(m + 1)]
    # coeff[k][r] = [X^r] (X-1)...(X-k). High powers can be discarded.
    coeff = [[1] + [0]*(n-1)]
    for k in range(1, m+1):
        v = coeff[-1]
        coeff.append([(v[r-1] if r else 0) - k*v[r] for r in range(n)])
    # Columns are indexed by interpolation nodes.
    columns = []
    for a,b in holes:
        # c[r][s] = [X^r Y^s] m! times the cardinal polynomial.
        c = [[0]*n for _ in range(n)]
        for k in range(a-1, m+2-b):
            for l in range(b-1, m+1-k):
                weight = ((-1)**(k+l-a-b+2) * comb(k, a-1) * comb(l, b-1)
                          * (fact[m] // (fact[k]*fact[l])))
                for r in range(min(n, k+1)):
                    value = weight*coeff[k][r]
                    for s in range(min(n, l+1)):
                        c[r][s] += value*coeff[l][s]
        # Under X=d*x/(1+x+y), Y=d*y/(1+x+y), each column basis
        # polynomial becomes d^m*x^(i-1)*y^(j-1)/(1+x+y)^m.
        column = []
        for i,j in holes:
            v = [0]*(i+j-1)
            for r in range(i):
                for s in range(j):
                    h = m-r-s
                    v[r+s] += c[r][s]*comb(h,i-1-r)*comb(h-i+1+r,j-1-s)
            column.append(fmpz_poly(v))
        columns.append(column)
    return [list(row) for row in zip(*columns)]


def evaluate(matrix, d):
    return fmpz_mat([[entry(d) for entry in row] for row in matrix])


def det_poly(matrix):
    """Exact Gaussian elimination over Z[d] with every division checked."""
    a = [row.copy() for row in matrix]
    n = len(a)
    sign, last = 1, fmpz_poly([1])
    for k in range(n-1):
        p = next((i for i in range(k,n) if a[i][k]), None)
        check(p is not None, "singular polynomial matrix")
        if p != k:
            a[p], a[k] = a[k], a[p]
            sign *= -1
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = pivot*a[i][j]-a[i][k]*a[k][j]
                a[i][j], remainder = divmod(numerator, last)
                check(not remainder, "inexact polynomial division")
        last = pivot
    return sign*a[-1][-1]


def difference_coefficients(poly, base):
    """Return Delta^k poly(base) via the ordinary-power to falling-factorial basis."""
    shifted = poly(fmpz_poly([base, 1]))
    # In a product by x, the kth falling factorial contributes to positions
    # k and k+1 with multipliers k and 1. Use Horner's rule on shifted.
    values = []
    for power in range(shifted.degree(), -1, -1):
        values = ([int(shifted[power])] +
                  [values[i-1]+(i*values[i] if i < len(values) else 0)
                   for i in range(1, len(values)+1)])
    return [factorial(k)*v for k,v in enumerate(values)]


def bridge_certificate(matrix, degree):
    """Prove strict negativity on the whole real interval [40,56].

    Matrix row (i,j) has degree at most i+j-2. Hence their sum is a
    determinant degree bound. Interpolate degree! times B(40+16*x)
    by forward differences at integer x. The out-of-range evaluations
    are formal polynomial evaluations only.
    """
    values = [int(evaluate(matrix, 40+16*x).det()) for x in range(degree+1)]
    poly, basis, weight = fmpz_poly(), fmpz_poly([1]), factorial(degree)
    for k in range(degree+1):
        poly += weight*values[0]*basis
        basis *= fmpz_poly([-k, 1])
        values = [b-a for a,b in zip(values, values[1:])]
        weight //= k+1
    check(poly.degree() == degree, "incorrect bridge degree")
    # Coefficients of (1+t)^degree poly(t/(1+t)). Strict signs include
    # both endpoints and certify the full interval by Bernstein positivity.
    result = [sum(poly[i]*comb(degree-i, j-i) for i in range(j+1))
              for j in range(degree+1)]
    check(all(x < 0 for x in result), "bridge interval sign failed")
    return result


def self_test():
    for m,d in [(2,5), (4,11), (7,14)]:
        p = [(a,b) for a in range(1,m+2) for b in range(1,m+3-a)]
        A = fmpz_mat([[a**(i-1)*b**(j-1)*(d-a-b)**(m+2-i-j)
                       for i,j in p] for a,b in p])
        B = evaluate(inverse_minor(m,p), d)
        product = A*B
        check(A.det() > 0, "unexpected sign for the full determinant")
        check(all(product[i,j] == (factorial(m)*d**m if i == j else 0)
                  for i in range(len(p)) for j in range(len(p))),
              "inverse identity failed")
    print("Three complete small inverse identities verified.")


def main():
    self_test()
    omitted = points("bridge.json", 37, 26)
    bridge = inverse_minor(37, omitted)
    for d in range(40,56):
        check(evaluate(bridge,d).det() < 0, f"bridge failed at {d}")
    print("Bridge verified by integer determinants at all degrees 40 through 55.")
    signs = bridge_certificate(bridge, sum(a+b-2 for a,b in omitted))
    check(len(signs) == 244, "incorrect number of bridge signs")
    print("Bridge also verified on [40,56] by 244 strict Bernstein signs.")
    holes = points("tail.json", 30, 15)
    tail = inverse_minor(30, holes)
    poly = det_poly(tail)
    check(poly.degree() == sum(a+b-2 for a,b in holes) == 122, "unexpected degree")
    shifted = poly(fmpz_poly([56, 1]))
    check(all(shifted[k] < 0 for k in range(123)), "power basis sign failed")
    print("Tail polynomial negative for real d >= 56 by 123 strict power signs.")
    coeffs = difference_coefficients(poly, 56)
    check(len(coeffs) == 123 and all(v < 0 for v in coeffs), "sign check failed")
    for d in [56,57,65,178,389]:
        value = sum(comb(d-56,k)*v for k,v in enumerate(coeffs))
        check(value == poly(d) == evaluate(tail,d).det(), "evaluation mismatch")
    print("Tail verified for all integer degrees >= 56 by 123 strict Newton signs.")


if __name__ == "__main__":
    main()
