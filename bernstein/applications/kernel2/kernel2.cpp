// kernel2: independent branch and bound kernel for the degree-22 projection test.
//
// Written from threshold22.tex (Theorem cert, Section 5.3) without reading the reference kernels.
// Soundness argument and rounding analysis: SPEC.md and NOTES.md, section "Kernel arithmetic".
//
// Input  : argv[1] = Gram file (309*309 little-endian int64, scale 2^48, symmetric).
//          stdin  = lines "id cube budget [gramfile]" with cube a 153-character string over {0,1,*};
//          an optional gram file replaces the current Gram for this and later tasks.
// Output : for every task one line
//            R id visits status maxdepth nresidual
//          followed by nresidual lines "r cube". status: 0 = exhausted, 1 = budget reached
//          (residual cubes listed), 2 = a cube with all 153 labels fixed was not discharged
//          (listed as residual), 3 = aborted by a failed bound check (cube NOT exhausted).
//
// Arithmetic: IEEE binary64, round to nearest, no contraction (-ffp-contract=off), every
// multiply-subtract of the elimination is an explicit std::fma, sqrt and division correctly rounded.
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

static constexpr int NL = 153;       // labels of C'
static constexpr int NC = 306;       // constraint columns: k = absent (22^22 e), NL+k = present (A_k)
static constexpr int N = 309;        // plus three targets
static constexpr int LD = 320;       // padded row length (multiple of 64)
static constexpr double ETA = 0x1p-29;   // one-time diagonal allowance
static constexpr double PHI = 0x1p-42;   // pivot floor
static constexpr double BETA = 1.1;      // bound on every factor used
static constexpr double TAU = 0x1p-50;   // margin in the final 3x3 test
static constexpr double UR = 0x1p-53;    // unit roundoff

static int HMODE = 8;
static uint64_t TRACE = 0;   // if nonzero, print every TRACE-th tested node (path, B, verdict) to stderr
static double Gp[N][LD] __attribute__((aligned(64)));   // G' = G/2^48 + ETA*I (exact)

static void die(const char* m) { fprintf(stderr, "kernel2: %s\n", m); exit(2); }

static void load_gram(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) die("cannot open gram");
    std::vector<int64_t> g((size_t)N * N);
    if (fread(g.data(), sizeof(int64_t), g.size(), f) != g.size()) die("short gram");
    fclose(f);
    memset(Gp, 0, sizeof(Gp));
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            int64_t v = g[(size_t)i * N + j];
            if (v != g[(size_t)j * N + i]) die("gram not symmetric");
            // bounds assumed by the rounding analysis: |G| < 1.01 (scale 2^48), constraint
            // diagonals < 1.01, target diagonals < 0.32, all diagonals positive
            if (v >= (int64_t)(1.01 * 281474976710656.0) || v <= -(int64_t)(1.01 * 281474976710656.0)) die("gram entry bound");
            if (i == j) {
                if (v <= 0) die("gram diagonal not positive");
                if (i >= NC && v >= (int64_t)(0.32 * 281474976710656.0)) die("target diagonal bound");
            }
            double x = (double)v;                       // exact: |v| < 2^53
            if ((int64_t)x != v) die("inexact conversion");
            x = x * 0x1p-48;                            // exact scaling by a power of two
            if (i == j) {
                double y = x + ETA;                     // must be exact
                if (y - x != ETA || y - ETA != x) die("eta not exact");
                x = y;
            }
            Gp[i][j] = x;
        }
}

struct Search {
    double L[NL + 1][LD] __attribute__((aligned(64)));      // factor rows of the current path
    double DG[NL + 2][LD] __attribute__((aligned(64)));     // reduced diagonal s_jj after r rows
    double T0[NL + 2][LD] __attribute__((aligned(64)));     // reduced s_{j,306}
    double T1[NL + 2][LD] __attribute__((aligned(64)));     // reduced s_{j,307}
    double T2[NL + 2][LD] __attribute__((aligned(64)));     // reduced s_{j,308}
    double S[LD] __attribute__((aligned(64)));
    double MASK[LD] __attribute__((aligned(64)));           // 1 for columns that may still be used
    int col[NL + 1];
    signed char flag[NL];
    uint64_t visits, budget;
    int status, maxdepth;
    std::vector<std::string> residual;

    void init_root() {
        for (int j = 0; j < LD; j++) {
            if (j < N) {
                DG[0][j] = Gp[j][j];
                T0[0][j] = Gp[j][306];
                T1[0][j] = Gp[j][307];
                T2[0][j] = Gp[j][308];
            } else DG[0][j] = T0[0][j] = T1[0][j] = T2[0][j] = 0.0;
        }
    }

    std::string cube_string() const {
        std::string s(NL, '*');
        for (int k = 0; k < NL; k++) if (flag[k] >= 0) s[k] = (char)('0' + flag[k]);
        return s;
    }

    // Impose column c as row r. Rows 0..r-1 exist. Returns false if a bound check failed.
    bool impose(int r, int c) {
        double* __restrict s = S;
        const double* g = Gp[c];
        // s_j = G'_cj - sum_{m<r} L_mc L_mj, one fma per term, in the order m = 0, 1, ..., r-1.
        // Blocked over j (64 columns kept in registers); the operation sequence for every j is
        // exactly the unblocked one.
        for (int j0 = 0; j0 < LD; j0 += 64) {
            double acc[64] __attribute__((aligned(64)));
            for (int t = 0; t < 64; t++) acc[t] = g[j0 + t];
            for (int m = 0; m < r; m++) {
                const double na = -L[m][c];
                const double* __restrict lm = L[m] + j0;
                for (int t = 0; t < 64; t++) acc[t] = std::fma(na, lm[t], acc[t]);
            }
            for (int t = 0; t < 64; t++) s[j0 + t] = acc[t];
        }
        const double w = s[c];
        if (!(w == DG[r][c])) return false;              // the two chains must agree bitwise
        if (!(w < 1.03)) return false;                    // pivots stay below 1.03 (NaN fails too)
        const double mm = (w > PHI) ? w : PHI;            // floored pivot
        const double sq = std::sqrt(mm);
        const double q = 1.0 / sq;                        // computed reciprocal square root
        double* __restrict lr = L[r];
        int bad = 0;
        for (int j = 0; j < LD; j++) {
            double v = s[j] * q;
            lr[j] = v;
            double av = MASK[j] != 0.0 ? std::fabs(v) : 0.0;
            bad += !(av <= BETA);
        }
        if (bad) return false;
        col[r] = c;
        const double* __restrict d0 = DG[r]; double* __restrict d1 = DG[r + 1];
        const double* __restrict a0 = T0[r]; double* __restrict a1 = T0[r + 1];
        const double* __restrict b0 = T1[r]; double* __restrict b1 = T1[r + 1];
        const double* __restrict c0 = T2[r]; double* __restrict c1 = T2[r + 1];
        const double l0 = lr[306], l1 = lr[307], l2 = lr[308];
        for (int j = 0; j < LD; j++) {
            const double lj = lr[j];
            d1[j] = std::fma(-lj, lj, d0[j]);
            a1[j] = std::fma(-lj, l0, a0[j]);
            b1[j] = std::fma(-lj, l1, b0[j]);
            c1[j] = std::fma(-lj, l2, c0[j]);
        }
        return true;
    }

    // Rigorous test 1/16 I - B > 0 for B after r rows (see NOTES.md "final test").
    bool passes(int r) const {
        const double b11 = T0[r][306], b12 = T0[r][307], b13 = T0[r][308];
        const double b22 = T1[r][307], b23 = T1[r][308], b33 = T2[r][308];
        // all entries must be finite and of modulus at most 0.4
        if (!(std::fabs(b11) <= 0.4 && std::fabs(b12) <= 0.4 && std::fabs(b13) <= 0.4 &&
              std::fabs(b22) <= 0.4 && std::fabs(b23) <= 0.4 && std::fabs(b33) <= 0.4)) return false;
        const double a = (0.0625 - b11) - TAU, b = (0.0625 - b22) - TAU, c = (0.0625 - b33) - TAU;
        const double d = -b12, e = -b13, f = -b23;
        if (!(a > 0.0)) return false;
        const double p1 = a * b, p2 = d * d;
        const double m2 = p1 - p2;
        if (!(m2 > 4.0 * UR * (std::fabs(p1) + p2) + 0x1p-1000)) return false;
        const double bc = b * c, ff = f * f, dc = d * c, fe = f * e, df = d * f, be = b * e;
        const double m3 = a * (bc - ff) - d * (dc - fe) + e * (df - be);
        const double s3 = std::fabs(a) * (std::fabs(bc) + ff) + std::fabs(d) * (std::fabs(dc) + std::fabs(fe)) +
                          std::fabs(e) * (std::fabs(df) + std::fabs(be));
        if (!(m3 > 12.0 * UR * s3 + 0x1p-1000)) return false;
        return true;
    }

    // Branching heuristic (affects only running time, never soundness).
    static bool approx_pd(double x11, double x12, double x13, double x22, double x23, double x33) {
        if (!(x11 > 0)) return false;
        double m2 = x11 * x22 - x12 * x12;
        if (!(m2 > 0)) return false;
        double m3 = x11 * (x22 * x33 - x23 * x23) - x12 * (x12 * x33 - x23 * x13) + x13 * (x12 * x23 - x22 * x13);
        return m3 > 0;
    }
    static void eig3(const double B[3][3], double lam[3], double V[3][3]) {
        double M[3][3]; memcpy(M, B, sizeof M);
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) V[i][j] = (i == j);
        for (int sweep = 0; sweep < 10; sweep++) {
            double off = std::fabs(M[0][1]) + std::fabs(M[0][2]) + std::fabs(M[1][2]);
            if (off < 1e-30) break;
            for (int p = 0; p < 2; p++)
                for (int qq = p + 1; qq < 3; qq++) {
                    if (std::fabs(M[p][qq]) < 1e-300) continue;
                    double th = (M[qq][qq] - M[p][p]) / (2 * M[p][qq]);
                    double t = (th >= 0 ? 1.0 : -1.0) / (std::fabs(th) + std::sqrt(th * th + 1));
                    double cs = 1 / std::sqrt(t * t + 1), sn = t * cs;
                    for (int k = 0; k < 3; k++) {
                        double mkp = M[k][p], mkq = M[k][qq];
                        M[k][p] = cs * mkp - sn * mkq; M[k][qq] = sn * mkp + cs * mkq;
                    }
                    for (int k = 0; k < 3; k++) {
                        double mpk = M[p][k], mqk = M[qq][k];
                        M[p][k] = cs * mpk - sn * mqk; M[qq][k] = sn * mpk + cs * mqk;
                    }
                    for (int k = 0; k < 3; k++) {
                        double vkp = V[k][p], vkq = V[k][qq];
                        V[k][p] = cs * vkp - sn * vkq; V[k][qq] = sn * vkp + cs * vkq;
                    }
                }
        }
        for (int k = 0; k < 3; k++) lam[k] = M[k][k];
    }
    int choose(int r) const {
        const double Bm[3][3] = {{T0[r][306], T0[r][307], T0[r][308]},
                                 {T0[r][307], T1[r][307], T1[r][308]},
                                 {T0[r][308], T1[r][308], T2[r][308]}};
        double lam[3], V[3][3];
        eig3(Bm, lam, V);
        double wv[3];
        for (int k = 0; k < 3; k++) {
            double ex = std::max(0.0, lam[k] - 0.0625);
            if (HMODE == 6) wv[k] = ex * ex + 1e-14;
            else if (HMODE == 7) wv[k] = std::max(0.0, lam[k]);
            else if (HMODE == 9) wv[k] = std::sqrt(ex) + 1e-4;
            else wv[k] = ex + 1e-7;
        }
        const double* d = DG[r]; const double* x0 = T0[r]; const double* x1 = T1[r]; const double* x2 = T2[r];
        double best = -1e300; int bk = -1;
        if (HMODE == 8) {
            // same arithmetic as the generic loop below, arranged in vectorisable column loops
            alignas(64) double gain[LD];
            alignas(64) double clo[LD];
            const double v00 = V[0][0], v10 = V[1][0], v20 = V[2][0];
            const double v01 = V[0][1], v11 = V[1][1], v21 = V[2][1];
            const double v02 = V[0][2], v12 = V[1][2], v22 = V[2][2];
            const double w0 = wv[0], w1 = wv[1], w2 = wv[2];
            const double B00 = Bm[0][0], B01 = Bm[0][1], B02 = Bm[0][2], B11 = Bm[1][1], B12 = Bm[1][2], B22 = Bm[2][2];
            for (int j = 0; j < LD; j++) {
                const double dj = d[j] > 1e-12 ? d[j] : 1e-12;
                const double a0 = x0[j], a1 = x1[j], a2 = x2[j];
                double acc = 0;
                double pr = v00 * a0 + v10 * a1 + v20 * a2; acc += w0 * pr * pr;
                pr = v01 * a0 + v11 * a1 + v21 * a2; acc += w1 * pr * pr;
                pr = v02 * a0 + v12 * a1 + v22 * a2; acc += w2 * pr * pr;
                gain[j] = acc / dj;
                const double iv = 1.0 / dj;
                const double x11 = 0.0625 - B00 + a0 * a0 * iv - 1e-12, x12 = -B01 + a0 * a1 * iv, x13 = -B02 + a0 * a2 * iv;
                const double x22 = 0.0625 - B11 + a1 * a1 * iv - 1e-12, x23 = -B12 + a1 * a2 * iv;
                const double x33 = 0.0625 - B22 + a2 * a2 * iv - 1e-12;
                const double m2 = x11 * x22 - x12 * x12;
                const double m3 = x11 * (x22 * x33 - x23 * x23) - x12 * (x12 * x33 - x23 * x13) + x13 * (x12 * x23 - x22 * x13);
                clo[j] = (x11 > 0 && m2 > 0 && m3 > 0) ? 1.0 : 0.0;
            }
            for (int k = 0; k < NL; k++) {
                if (flag[k] >= 0) continue;
                const bool c0 = clo[k] != 0.0, c1 = clo[k + NL] != 0.0;
                double s;
                if (c0 && c1) s = 4e300;
                else if (c0) s = 1e200 + gain[k + NL];
                else if (c1) s = 1e200 + gain[k];
                else s = std::sqrt(gain[k]) + std::sqrt(gain[k + NL]);
                if (s > best) { best = s; bk = k; }
            }
            return bk;
        }
        for (int k = 0; k < NL; k++) {
            if (flag[k] >= 0) continue;
            double gain[2]; bool cl[2];
            for (int h = 0; h < 2; h++) {
                int j = k + h * NL;
                double dj = d[j] > 1e-12 ? d[j] : 1e-12;
                double acc = 0;
                for (int e = 0; e < 3; e++) {
                    double pr = V[0][e] * x0[j] + V[1][e] * x1[j] + V[2][e] * x2[j];
                    acc += wv[e] * pr * pr;
                }
                gain[h] = acc / dj;
                if (HMODE >= 1) {
                    double b0 = x0[j], b1 = x1[j], b2 = x2[j];
                    double iv = 1.0 / dj;
                    cl[h] = approx_pd(0.0625 - Bm[0][0] + b0 * b0 * iv - 1e-12, -Bm[0][1] + b0 * b1 * iv, -Bm[0][2] + b0 * b2 * iv,
                                      0.0625 - Bm[1][1] + b1 * b1 * iv - 1e-12, -Bm[1][2] + b1 * b2 * iv,
                                      0.0625 - Bm[2][2] + b2 * b2 * iv - 1e-12);
                } else cl[h] = false;
            }
            double s;
            if (HMODE == 0) s = std::min(gain[0], gain[1]);
            else if (HMODE == 1) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e300 * 0 + 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = std::min(gain[0], gain[1]);
            } else if (HMODE == 2) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = gain[0] + gain[1];
            } else if (HMODE == 3) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = std::max(gain[0], gain[1]);
            } else if (HMODE == 5) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = (gain[0] + 1e-9) * (gain[1] + 1e-9);
            } else if (HMODE == 6 || HMODE == 7 || HMODE == 9) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = gain[0] + gain[1];
            } else if (HMODE == 8) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = std::sqrt(gain[0]) + std::sqrt(gain[1]);
            } else if (HMODE == 10 || HMODE == 11) {
                double pw = HMODE == 10 ? 0.35 : 0.65;
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + gain[1];
                else if (cl[1]) s = 1e200 + gain[0];
                else s = std::pow(gain[0], pw) + std::pow(gain[1], pw);
            } else if (HMODE == 12) {
                if (cl[0] && cl[1]) s = 4e300;
                else if (cl[0]) s = 1e200 + std::sqrt(gain[1]);
                else if (cl[1]) s = 1e200 + std::sqrt(gain[0]);
                else s = std::sqrt(gain[0]) + std::sqrt(gain[1]);
            } else {
                s = -k;   // fixed label order
            }
            if (s > best) { best = s; bk = k; }
        }
        return bk;
    }

    // r rows imposed, test failed: branch on a free label.
    void expand(int r) {
        if (r > maxdepth) maxdepth = r;
        int k = choose(r);
        if (k < 0) { status = std::max(status, 2); residual.push_back(cube_string()); return; }
        MASK[k] = MASK[NL + k] = 0.0;   // columns of a fixed label are never used again
        for (int h = 0; h < 2 && status != 3; h++) {
            flag[k] = (signed char)h;
            if (visits >= budget) {
                residual.push_back(cube_string());
                if (status < 1) status = 1;
            } else {
                node(r, h ? NL + k : k);
            }
        }
        flag[k] = -1;
        MASK[k] = MASK[NL + k] = 1.0;
    }

    uint64_t tests = 0;
    bool test(int r) {
        bool v = passes(r);
        tests++;
        if (TRACE && tests % TRACE == 0) {
            fprintf(stderr, "T %d", v ? 1 : 0);
            for (int m = 0; m < r; m++) fprintf(stderr, " %d", col[m]);
            fprintf(stderr, " | %a %a %a %a %a %a\n", T0[r][306], T0[r][307], T0[r][308], T1[r][307], T1[r][308], T2[r][308]);
        }
        return v;
    }

    void node(int r, int c) {
        visits++;
        if (!impose(r, c)) { status = 3; return; }
        if (test(r + 1)) return;
        expand(r + 1);
    }

    void run(const std::string& cube, uint64_t bud) {
        visits = 0; budget = bud; status = 0; maxdepth = 0; residual.clear();
        for (int j = 0; j < LD; j++) MASK[j] = (j < N) ? 1.0 : 0.0;
        for (int k = 0; k < NL; k++) flag[k] = (cube[k] == '*') ? -1 : (signed char)(cube[k] - '0');
        init_root();
        visits = 1;
        int r = 0;
        // impose the fixed constraints of the cube in increasing label order, testing after each
        for (int k = 0; k < NL; k++) {
            if (cube[k] == '*') continue;
            MASK[k] = MASK[NL + k] = 0.0;
            int c = (cube[k] == '1') ? NL + k : k;
            if (!impose(r, c)) { status = 3; return; }
            r++;
            if (test(r)) return;
        }
        expand(r);
    }
};

int main(int argc, char** argv) {
    if (argc < 2) die("usage: kernel2 gram.bin < tasks");
    load_gram(argv[1]);
    if (getenv("KERNEL2_H")) HMODE = atoi(getenv("KERNEL2_H"));
    if (getenv("KERNEL2_TRACE")) TRACE = strtoull(getenv("KERNEL2_TRACE"), 0, 10);
    Search* S = (Search*)aligned_alloc(64, sizeof(Search));
    std::string current = argv[1];
    char line[2048];
    while (fgets(line, sizeof line, stdin)) {
        char id[256], cube[256], gpath[1024];
        unsigned long long bud;
        int nf = sscanf(line, "%255s %255s %llu %1023s", id, cube, &bud, gpath);
        if (nf < 3) continue;
        if (nf == 4 && current != gpath) { load_gram(gpath); current = gpath; }
        std::string cs(cube);
        if (cs.size() != (size_t)NL) die("cube length");
        for (char ch : cs) if (ch != '0' && ch != '1' && ch != '*') die("cube char");
        S->run(cs, bud);
        printf("R %s %llu %d %d %zu\n", id, (unsigned long long)S->visits, S->status, S->maxdepth, S->residual.size());
        for (auto& x : S->residual) printf("r %s\n", x.c_str());
        fflush(stdout);
    }
    return 0;
}
