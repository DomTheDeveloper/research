// Integer enclosure verifier for degree-21 triangular Bernstein minors.
// Use degree21.py to build and feed this program one complete branch at a time.
// Every entry of the true (scaled) reduced matrix lies within err of a[i][j].
// Requires GMP, C++17, a 64-bit long and signed 128-bit integer arithmetic.
#include <algorithm>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Z = mpz_class;
using L = int64_t;
using XL = __int128;
using Rows = vector<vector<Z>>;
static_assert(sizeof(long) == 8, "Requires a 64-bit long");
constexpr int degree = 21, prec = 410;
inline Z up(const Z &a, const Z &b) {
  Z q;
  mpz_cdiv_q(q.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
  return q;
}
struct Matrix {
  Rows a;
  Z err;
  vector<int> ids;
  int at(int label) const {
    for (int i = 0; i < (int)ids.size(); i++)
      if (ids[i] == label)
        return i;
    throw runtime_error("missing index");
  }
  Matrix reduce(int k, bool include) const {
    Matrix B;
    int n = ids.size();
    B.ids = ids;
    B.ids.erase(B.ids.begin() + k);
    B.a = Rows(n - 1);
    B.err = err;
    if (!include) {
      for (int i = 0; i < n; i++)
        if (i != k) {
          auto &r = B.a[i - (i > k)];
          r = a[i];
          r.erase(r.begin() + k);
        }
      return B;
    }
    Z p = a[k][k], u = 0, v = 0, t;
    if (p <= err)
      throw runtime_error("pivot");
    for (int i = 0; i < n; i++)
      if (i != k) {
        if (abs(a[i][k]) > u)
          u = abs(a[i][k]);
        if (abs(a[k][i]) > v)
          v = abs(a[k][i]);
      }
    // The first term bounds the exact Schur update over the input box.
    // The next two cover the rounded product and the fixed-point multiplier.
    B.err = up(err * (p + u) * (p + v), (p - err) * (p - err)) + 1 +
            up(v, Z(1) << prec);
    for (int i = 0; i < n; i++)
      if (i != k) {
        auto &r = B.a[i - (i > k)];
        r.resize(n - 1);
        Z q = (a[i][k] << prec) / p;
        for (int j = 0; j < n; j++)
          if (j != k) {
            t = q * a[k][j];
            r[j - (j > k)] = a[i][j] - (t >> prec);
          }
      }
    return B;
  }
};
Matrix make() {
  Matrix M;
  Z f = 1;
  for (int i = 1; i <= degree; i++)
    f *= i;
  // Lexicographic order. Each factorial division is exact by the multinomial
  // identity.
  for (int i = 1; i <= degree - 2; i++)
    for (int j = 1; i + j < degree; j++) {
      int k = degree - i - j;
      vector<Z> r;
      M.ids.push_back(M.ids.size());
      for (int a = 1; a <= degree - 2; a++)
        for (int b = 1; a + b < degree; b++) {
          Z z = f;
          auto mul = [&z](int x, int n) {
            Z t;
            mpz_ui_pow_ui(t.get_mpz_t(), x, n);
            z *= t;
            mpz_fac_ui(t.get_mpz_t(), n);
            z /= t;
          };
          mul(i, a);
          mul(j, b);
          mul(k, degree - a - b);
          r.push_back(z << prec);
        }
      M.a.push_back(move(r));
    }
  return M;
}
// Try a fast, conservative integer lower bound, then a longer one.
bool fast(vector<vector<L>> &a) {
  int n = a.size();
  for (int k = 0; k < n; k++) {
    // Subtract n from each remaining diagonal after each rounded
    // update. This lower-bounds the exact Schur complement in PSD order.
    L p = a[k][k];
    if (p <= 0)
      return false;
    for (int i = k + 1; i < n; i++) {
      for (int j = k + 1; j <= i; j++) {
        XL y = (XL)a[i][k] * a[j][k] / p;
        // The product and subtraction fit because |a_ij| <= 2^63
        // and p is positive. Fall back before any narrowing overflow.
        XL b = (XL)a[i][j] - y - (i == j ? n : 0);
        if (b < INT64_MIN || b > INT64_MAX)
          return false;
        a[i][j] = (L)b;
      }
    }
  }
  return true;
}
bool positive(const Matrix &M, const L *w) {
  int n = M.ids.size();
  if (!n)
    return true;
  int shift = 0;
  for (int i = 0; i < n; i++) {
    if (w[i] <= 0 || M.a[i][i] <= 0)
      return false;
    Z x = 2 * M.a[i][i] * w[i];
    shift = max(shift, (int)mpz_sizeinbase(x.get_mpz_t(), 2) - 62);
  }
  Z e = 2 * M.err * (*max_element(w, w + n));
  vector<vector<L>> a(n);
  // Entrywise floor costs less than one more unit, including negative entries.
  Z pad = n * (1 + up(e, Z(1) << shift)), z;
  bool fits = true;
  for (int i = 0; i < n && fits; i++) {
    a[i].resize(i + 1);
    for (int j = 0; j <= i; j++) {
      z = M.a[i][j] * w[j] + M.a[j][i] * w[i];
      z >>= shift;
      if (j == i)
        z -= pad;
      if (!z.fits_slong_p()) {
        fits = false;
        break;
      }
      a[i][j] = z.get_si();
    }
  }
  if (fits && fast(a))
    return true;
  int s = max(0, shift - 80);
  Rows b(n);
  pad = n * (1 + up(e, Z(1) << s));
  for (int i = 0; i < n; i++) {
    b[i].resize(i + 1);
    for (int j = 0; j <= i; j++) {
      z = M.a[i][j] * w[j] + M.a[j][i] * w[i];
      b[i][j] = z >> s;
      if (j == i)
        b[i][j] -= pad;
    }
  }
  for (int k = 0; k < n; k++) {
    Z p = b[k][k];
    if (p <= 0)
      return false;
    for (int i = k + 1; i < n; i++) {
      for (int j = k + 1; j <= i; j++)
        b[i][j] -= b[i][k] * b[j][k] / p;
      b[i][i] -= n;
    }
  }
  return true;
}
struct Checker {
  const L *it;
  const L *end;
  int total = 0, bad = 0;
  L read() {
    if (it == end)
      throw runtime_error("end");
    return *it++;
  }
  void visit(const Matrix &M) {
    auto s = read();
    if (s == -1) {
      int n = M.ids.size();
      if (end - it < n)
        throw runtime_error("short leaf");
      if (!positive(M, it)) {
        cout << "failure " << total << "\n";
        bad++;
      }
      it += n;
      total++;
      return;
    }
    if (s < 0 || s >= 190)
      throw runtime_error("bad label");
    int k = M.at(s);
    visit(M.reduce(k, false));
    visit(M.reduce(k, true));
  }
};
int main() {
  try {
    ios::sync_with_stdio(false);
    vector<L> seq;
    L x;
    while (cin >> x)
      seq.push_back(x);
    if (!cin.eof() || seq.empty())
      throw runtime_error("input");
    Checker c{seq.data(), seq.data() + seq.size()};
    Matrix M = make();
    L n = c.read();
    if (n < 0 || n > 190)
      throw runtime_error("prefix");
    for (int i = 0; i < n; i++) {
      L s = c.read();
      if (s < -190 || s >= 190)
        throw runtime_error("prefix index");
      M = M.reduce(M.at(s < 0 ? -1 - s : s), s >= 0);
    }
    c.visit(M);
    if (c.it != c.end)
      throw runtime_error("trailing");
    cout << "leaves " << c.total << " failed " << c.bad << endl;
    return c.bad ? 1 : 0;
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
}
