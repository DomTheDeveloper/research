"""Generate an optimized kernel from the pinned kernel2 source, keeping its proof checks."""
from pathlib import Path
import hashlib
import sys
src = Path('kernel2.cpp').read_bytes()
if hashlib.sha256(src).hexdigest() != '07dc90e53d62dcaeaa2eab3fc36de5e468233458140760bce13c65afac446f0a':
    raise ValueError('unexpected kernel2.cpp')
s=src.decode()
def edit(a,b):
    global s
    if s.count(a)!=1: raise ValueError(a)
    s=s.replace(a,b)
def section(a,b,replacement):
    edit(s[s.index(a):s.index(b,s.index(a))],replacement)
edit('(Search*)aligned_alloc(64, sizeof(Search))','new Search{}')

edit('    return 0;\n}', '    delete S;\n    return 0;\n}')
if '--stock' not in sys.argv:
    edit('struct Search {',r"""
#include <immintrin.h>
#ifndef BLOCK
#define BLOCK 12
#endif
#ifndef KEEP
#define KEEP 6
#endif
#ifndef POLICY
#define POLICY 5
#endif
struct Search {
    // Version t is unique to the path ending in row t-1.
    static constexpr int NB = NL / BLOCK + 1;
    uint64_t clockid=0, version[NL+1]{}, stamp[NB][NC]{};
    alignas(64) double cache[NB][NC][LD];

    // Apply rows [lo,hi) to one row. Use only rows of
    // this exact prefix. The cache never crosses a task or Gram change.
    inline void reduce(double* __restrict dst, const double* __restrict src,
                       int c, int lo, int hi) const {
        for (int j=0;j<LD;j+=160) {
            __m512d a[20];
            #pragma GCC unroll 20
            for (int i=0;i<20;++i) a[i]=_mm512_load_pd(src+j+8*i);
            for (int m=lo;m<hi;++m) {
                auto x=_mm512_set1_pd(L[m][c]);
                #pragma GCC unroll 20
                for (int i=0;i<20;++i)
                    a[i]=_mm512_fnmadd_pd(x,_mm512_load_pd(L[m]+j+8*i),a[i]);
            }
            #pragma GCC unroll 20
            for (int i=0;i<20;++i) _mm512_store_pd(dst+j+8*i,a[i]);
        }
    }
    const double* base(int c, int t) {
        if (!t) return Gp[c];
        if (stamp[t][c]!=version[t*BLOCK]) {
            auto prev=base(c,t-1);
            reduce(cache[t][c],prev,c,(t-1)*BLOCK,t*BLOCK);
            stamp[t][c]=version[t*BLOCK];
        }
        return cache[t][c];
    }
""")
    section('        const double* g = Gp[c];','        const double w = s[c];',r"""
        const int t=std::max(0,r-KEEP)/BLOCK;
        reduce(s,base(c,t),c,t*BLOCK,r);
        if (++clockid==0) die("version overflow");
        version[r+1]=clockid;
""")
    section('        int bad = 0;', '        col[r] = c;',r"""
        __mmask8 bad=0;
        for (int j=0;j<LD;j+=8) {
            auto v=_mm512_mul_pd(_mm512_load_pd(s+j),_mm512_set1_pd(q));
            _mm512_store_pd(lr+j,v);
            bad |= _mm512_cmp_pd_mask(_mm512_abs_pd(v),_mm512_set1_pd(BETA),_CMP_NLE_UQ)
                 & _mm512_cmp_pd_mask(_mm512_load_pd(MASK+j),_mm512_setzero_pd(),_CMP_NEQ_UQ);
        }
        if (bad) return false;
""")
    edit('    // Branching heuristic',r"""
    // A terminal child needs only its pivot and three target factors.
    // DG[c] and Ti[c] already contain the same ordered FMA chains.
    bool terminal(int r,int c) {
        double w=DG[r][c];
        if (!(w<1.03)) return false;
        double q=1.0/std::sqrt(w>PHI?w:PHI);
        double x=T0[r][c]*q, y=T1[r][c]*q, z=T2[r][c]*q;
        if (!(std::fabs(w*q)<=BETA && std::fabs(x)<=BETA &&
              std::fabs(y)<=BETA && std::fabs(z)<=BETA)) return false;
        T0[r+1][306]=std::fma(-x,x,T0[r][306]);
        T0[r+1][307]=std::fma(-y,x,T0[r][307]);
        T0[r+1][308]=std::fma(-z,x,T0[r][308]);
        T1[r+1][307]=std::fma(-y,y,T1[r][307]);
        T1[r+1][308]=std::fma(-z,y,T1[r][308]);
        T2[r+1][308]=std::fma(-z,z,T2[r][308]);
        col[r]=c;
        return passes(r+1);
    }

    // Branching heuristic""")
    edit('        visits++;\n        if (!impose', '''        visits++;
        if (terminal(r,c)) { if (TRACE) test(r+1); return; }
        if (!impose''')
    edit('    int choose(int r) const {', r"""
    int choose(int r) const {
        // Rank-one determinant lemma. This is a score, NEVER a certificate.
        // When A = I/16 - B has one negative eigenvalue, score > 1
        // predicts that the child closes. Use the other child's score
        // to break ties. Fall back to the original rule for other inertia.
        if constexpr (POLICY == 5) {
            double a=0.0625-T0[r][306], b=0.0625-T1[r][307], c=0.0625-T2[r][308];
            double d=-T0[r][307], e=-T0[r][308], f=-T1[r][308];
            double A=b*c-f*f, B=a*c-e*e, C=a*b-d*d;
            double D=e*f-d*c, E=d*f-b*e, F=d*e-a*f;
            double det=a*A+d*D+e*E;
            if (det<0 && std::max({a,b,c})>0) {
                double u=-1/det;
                // Approximate the bad direction by a column of adj(A + t I).
                // Four Newton steps from above on det(A + t I) = 0.
                double X=0,Y=0,Z=0;
                {
                    double tr=a+b+c, pair=A+B+C;
                    double t=std::max({std::abs(d)+std::abs(e)-a,
                                       std::abs(d)+std::abs(f)-b,
                                       std::abs(e)+std::abs(f)-c});
                    for(int it=0;it<4;it++) {
                        t-=(((t+tr)*t+pair)*t+det)/((3*t+2*tr)*t+pair);
                    }
                    double aa=A+t*(b+c+t),bb=B+t*(a+c+t),cc=C+t*(a+b+t);
                    if (aa>=bb && aa>=cc) {X=aa; Y=D-t*d; Z=E-t*e;}
                    else if(bb>=cc) {X=D-t*d; Y=bb; Z=F-t*f;}
                    else {X=E-t*e; Y=F-t*f; Z=cc;}
                }
                A*=u; B*=u; C*=u; D*=2*u; E*=2*u; F*=2*u;
                alignas(64) double gain[LD], line[LD];
                for (int j=0;j<LD;j+=8) {
                    auto x=_mm512_load_pd(T0[r]+j), y=_mm512_load_pd(T1[r]+j), z=_mm512_load_pd(T2[r]+j);
                    auto v=x*(A*x+D*y+E*z)+y*(B*y+F*z)+C*z*z;
                    auto den=_mm512_max_pd(_mm512_load_pd(DG[r]+j),_mm512_set1_pd(PHI));
                    _mm512_store_pd(gain+j,v*_mm512_rcp14_pd(den));
                    _mm512_store_pd(line+j,_mm512_abs_pd(X*x+Y*y+Z*z)*_mm512_rsqrt14_pd(den));
                }
                __m512d best=_mm512_set1_pd(-1), who=_mm512_set1_pd(-1);
                for (int j=0;j<160;j+=8) {
                    auto x=_mm512_load_pd(gain+j), y=_mm512_loadu_pd(gain+NL+j);
                    auto hi=_mm512_max_pd(x,y), lo=_mm512_min_pd(x,y);
                    auto zero=_mm512_setzero_pd(), one=_mm512_set1_pd(1);
                    auto score=zero;
                    {
                        auto g0=_mm512_load_pd(line+j), g1=_mm512_loadu_pd(line+NL+j);
                        auto other=_mm512_mask_blend_pd(_mm512_cmp_pd_mask(x,y,_CMP_GT_OQ),g0,g1);
                        score=g0+g1;
                        auto mask=_mm512_cmp_pd_mask(hi,one,_CMP_GE_OQ);
                        auto both=_mm512_cmp_pd_mask(lo,one,_CMP_GE_OQ);
                        score=_mm512_mask_mov_pd(score,mask,1.0+other);
                        score=_mm512_mask_mov_pd(score,both,_mm512_set1_pd(2.0));
                    }
                    auto live=_mm512_cmp_pd_mask(_mm512_load_pd(MASK+j),zero,_CMP_GT_OQ);
                    if (j==152) live &= 1;
                    auto win=live & _mm512_cmp_pd_mask(score,best,_CMP_GT_OQ);
                    best=_mm512_mask_mov_pd(best,win,score);
                    who=_mm512_mask_mov_pd(who,win,_mm512_set1_pd(j));
                }
                auto mx=_mm512_reduce_max_pd(best);
                if (mx>=0) {
                    int lane=__builtin_ctz(_mm512_cmp_pd_mask(best,_mm512_set1_pd(mx),_CMP_EQ_OQ));
                    int k=lane+int(who[lane]);
                    if (k>=0 && k<NL && flag[k]<0) return k;
                }
            }
        }
""")
if '--bench' in sys.argv:
    edit('#include <cmath>', '#include <cmath>\n#include <time.h>')
    edit('        S->run(cs, bud);',r"""
        auto ns=[](int which) -> long long {
            timespec t;
            if(clock_gettime(which,&t)) die("clock");
            return 1000000000LL*t.tv_sec+t.tv_nsec;
        };
        auto w0=ns(CLOCK_MONOTONIC);
        auto c0=ns(CLOCK_THREAD_CPUTIME_ID);
        S->run(cs,bud);
        auto cpu=ns(CLOCK_THREAD_CPUTIME_ID)-c0;
        auto wall=ns(CLOCK_MONOTONIC)-w0;
        fprintf(stderr,"NS %s %lld %lld\n",id,cpu,wall);""")
print(s,end='')
