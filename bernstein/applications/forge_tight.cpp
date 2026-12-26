// Input Gram includes the single 2^-29 backward error allowance.
// Degree-22 branch and bound. Use C++20, -O3 -ffp-contract=off, no fast math.
// Forge 3.8 pending bits distribute jobs. The byte ranker is Optimize 5 catalog R0518.
// Each rank only selects a label. Both admissible children still receive the same proof test.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cassert>
#include <atomic>
#include <thread>
#include <vector>
#include <cstring>
#include <cfenv>
#include <limits>
#include <sched.h>
#include <time.h>
#include <immintrin.h>
using namespace std;
constexpr int N=153,R=306,M=312,D=154;
constexpr double delta=0.;
using I=uint64_t;
struct B {double a,b,c,d,e,f;};
struct alignas(64) Z{double w[M],x[M],y[M],z[M];B b;};
alignas(64) double A[M][M];
thread_local Z L[D];
alignas(64) thread_local double H[D][M];
thread_local int path[D];
void need(bool ok){if(!ok)abort();}
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
bool good(B h){
 double a=.0625-h.a-0x1p-37,b=-h.b,c=-h.c,d=.0625-h.d-0x1p-37,e=-h.e,f=.0625-h.f-0x1p-37;
 return a>0&&a*d-b*b>1.e-15&&a*(d*f-e*e)-b*(b*f-e*c)+c*(b*e-d*c)>1.e-16;
}
B child(B b,double x,double y,double z){
 return {b.a+delta-x*x,b.b-x*y,b.c-x*z,b.d+delta-y*y,b.e-y*z,b.f+delta-z*z};
}
void init(){
 need(fegetround()==FE_TONEAREST);
 auto&s=L[0];
 for(int i=0;i<R;i++){s.w[i]=A[i][i];s.x[i]=A[i][R];s.y[i]=A[i][R+1];s.z[i]=A[i][R+2];}
 s.b={A[R][R],A[R][R+1],A[R][R+2],A[R+1][R+1],A[R+1][R+2],A[R+2][R+2]};
}
static inline __m512i balanced(__m512i x,__m512i y){
 return _mm512_avg_epu8(_mm512_min_epu8(x,y),_mm512_avg_epu8(x,y));
}
int pick(int k){
 auto&s=L[k];B m=s.b;
 double v=m.a>=max(m.d,m.f),w=m.d>m.a&&m.d>=m.f,h=1-v-w;
 for(int t=0;t<6;t++){
  double x=m.a*v+m.b*w+m.c*h,y=m.b*v+m.d*w+m.e*h,z=m.c*v+m.e*w+m.f*h;
  v=x*8;w=y*8;h=z*8;
 }
 alignas(64) double scores[M];
 for(int i=0;i<M;i++){
  double z=s.x[i]*v+s.y[i]*w+s.z[i]*h;
  scores[i]=z*z/max(1.e-16,s.w[i]);
 }

#ifdef SUM_ORDER
 alignas(64) double pairscore[160];
 for(int i=0;i<153;i++)pairscore[i]=s.w[i]>0?scores[i]+scores[i+N]:-1.;
 for(int i=153;i<160;i++)pairscore[i]=-1.;
 __m512d hi=_mm512_set1_pd(-1.);
 for(int i=0;i<160;i+=8)hi=_mm512_max_pd(hi,_mm512_load_pd(pairscore+i));
 double mx=_mm512_reduce_max_pd(hi);
 if(mx<0)return -1;
 hi=_mm512_set1_pd(mx);
 for(int i=0;i<160;i+=8){
   unsigned mask=_mm512_cmp_pd_mask(hi,_mm512_load_pd(pairscore+i),_CMP_EQ_OQ);
   if(mask)return i+__builtin_ctz(mask);
 }
#else
 // Quantization affects only the order in which both children are checked.
 __m512d maximum=_mm512_set1_pd(1.e-100);
 for(int i=0;i<304;i+=8){
  auto live=_mm512_cmp_pd_mask(_mm512_load_pd(s.w+i),_mm512_setzero_pd(),_CMP_GT_OQ);
  maximum=_mm512_mask_max_pd(maximum,live,maximum,_mm512_load_pd(scores+i));
 }
 double top=_mm512_reduce_max_pd(maximum);
 for(int i=304;i<306;i++)if(s.w[i]>0)top=max(top,scores[i]);
 double scale=250./top;
 alignas(64) unsigned char bytes[384]={};
 for(int i=0;i<312;i+=8){
  auto live=_mm512_cmp_pd_mask(_mm512_load_pd(s.w+i),_mm512_setzero_pd(),_CMP_GT_OQ);
  auto q=_mm512_maskz_mul_pd(live,_mm512_load_pd(scores+i),_mm512_set1_pd(scale));
  auto t=_mm512_maskz_add_epi64(live,_mm512_set1_epi64(1),_mm512_cvttpd_epi64(q));
  _mm_storel_epi64((__m128i*)(bytes+i),_mm512_cvtepi64_epi8(t));
 }
 __m512i z[3],high=_mm512_setzero_si512();
 for(int t=0;t<3;t++){
  __m512i x=_mm512_load_si512(bytes+t*64),y=_mm512_loadu_si512(bytes+t*64+153);
  z[t]=balanced(x,y);
  if(t==2)z[t]=_mm512_maskz_mov_epi8((1ULL<<25)-1,z[t]);
  high=_mm512_max_epu8(high,z[t]);
 }
 for(int i=0;i<6;i++){
  auto idx=_mm512_set1_epi8(1<<i);
  alignas(64) static constexpr unsigned char a[64]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63};
  auto b=_mm512_xor_si512(idx,_mm512_load_si512(a));
  high=_mm512_max_epu8(high,_mm512_permutexvar_epi8(b,high));
 }
 for(int i=0;i<3;i++){
  unsigned long long mask=_mm512_cmpeq_epi8_mask(z[i],high);
  if(mask){int j=i*64+__builtin_ctzll(mask);need(j<153&&s.w[j]>0);return j;}
 }
#endif
 need(false);return -1;

}

// A stored column retains exactly the original FMA order up to a multiple
// of 22. A new path node always gets a fresh epoch. A sibling never sees a
// correction from a discarded prefix. A job has at most 10^10 visits.
constexpr int stride=22;
struct alignas(64) Store { double v[M]; uint64_t stamp; };
thread_local Store (*memo)[R];
thread_local uint64_t epoch[D],serial;
inline void project(int startp,int k,int i,double *__restrict g,const double* __restrict basecol){

#ifdef SCALAR
 copy(basecol,basecol+M,g);
 for(int p=startp;p<k;p++)
  for(int j=0;j<M;j++)g[j]=fma(-H[p][i],H[p][j],g[j]);
#else
 for(int j=0;j<M;j+=M/3){
  __m512d a[M/24];
  #pragma GCC unroll 18
  for(int l=0;l<M/24;l++)a[l]=_mm512_load_pd(basecol+j+8*l);
  for(int p=startp;p<k;p++){
   __m512d f=_mm512_set1_pd(H[p][i]);
   #pragma GCC unroll 18
   for(int l=0;l<M/24;l++)a[l]=_mm512_fnmadd_pd(f,_mm512_load_pd(H[p]+j+8*l),a[l]);
  }
  #pragma GCC unroll 18
  for(int l=0;l<M/24;l++)_mm512_store_pd(g+j+8*l,a[l]);
 }
#endif
}
inline void column(int k,int i,double* __restrict g){
#ifdef UNCACHED
 project(0,k,i,g,A[i]);return;
#endif
 int step=k/stride;
 if(step==0){project(0,k,i,g,A[i]);return;}
 int hit=step;
 while(hit && memo[hit][i].stamp!=epoch[hit*stride])--hit;
 const double* row=hit?memo[hit][i].v:A[i];
 if(hit<step){
  Store &c=memo[step][i];c.stamp=epoch[step*stride];
  project(hit*stride,step*stride,i,c.v,row);row=c.v;
 }
 project(step*stride,k,i,g,row);
}
bool apply(int k,int i){
 auto&s=L[k],&t=L[k+1];
 need(s.w[i]>0);
 double q=1./sqrt(max(0x1p-42,s.w[i]));
 double x=s.x[i]*q,y=s.y[i]*q,z=s.z[i]*q;
 need(fabs(x)<=1.1 && fabs(y)<=1.1 && fabs(z)<=1.1);
 t.b=child(s.b,x,y,z);
 if(good(t.b))return false;

 path[k]=i;need(++serial!=0);epoch[k+1]=serial;
 auto g=H[k];
 column(k,i,g);
 double vmax=0;
 for(int j=0;j<M;j++){
  double v=s.w[j]>0?g[j]*q:0.;
  vmax=max(vmax,fabs(v));g[j]=v;t.w[j]=s.w[j]+delta-v*v;
  t.x[j]=s.x[j]-v*x;t.y[j]=s.y[j]-v*y;t.z[j]=s.z[j]-v*z;
 }
 need(vmax<=1.1);
 t.w[i%N]=t.w[i%N+N]=-1;
 return true;
}
int maxCore;
struct Result {I visits=0,live=0;int peak=0,small=154;};
thread_local Result out;
// A budget exhausts the current job, never the proof obligation.
// Save whole assignments by label, independent of how a future build scores splits.
I budget;
using Pattern=array<char,154>;
vector<Pattern> work;
vector<vector<Pattern>> pending;
thread_local int current;
void save_frontier(int k){
 Pattern a{};fill(a.begin(),a.begin()+153,'*');
 for(int j=0;j<k;j++){
  int i=path[j]%N;
  need(a[i]=='*');
  a[i]='0'+(path[j]>=N);
 }
 pending[current].push_back(a);
 out.live++;
}
void visit(int k,int ones){
 if(ones>maxCore)return;
 if(k==153||out.visits>=budget){save_frontier(k);return;}
 need(++out.visits!=0);
 out.peak=max(k,out.peak);
 int i=pick(k);
 if(maxCore<105 && ones==maxCore){
  // All unassigned core labels must be absent when the ceiling is met.
  auto&s=L[k];double best=-1;
  for(int j=0;j<105;j++)if(s.w[j]>0){
   double q=(s.x[j]*s.x[j]+s.y[j]*s.y[j]+s.z[j]*s.z[j])/s.w[j];
   if(q>best){best=q;i=j;}
  }
 }
 need(i>=0 && i<153 && L[k].w[i]>0);
 for(int l=i;l<R;l+=N)if(!(l>=N && i<105 && ones==maxCore)&&apply(k,l))visit(k+1,ones+(l>=N && i<105));
}
struct Job{int code;Result result;};
int workers;
vector<Job> jobs;
atomic<int> nextblock(0);
atomic<unsigned long long> remaining[1024];
// Claim the least significant pending bit in the current block of 64.
// compare_exchange ensures at most one worker owns that job.
int claim(){
 for(;;){
  int b=nextblock.load(memory_order_relaxed);
  if(b*64>=(int)jobs.size())return jobs.size();
  auto &r=remaining[b];
  unsigned long long q=r.load(memory_order_relaxed);
  while(q){
   int bit=__builtin_ctzll(q);
   if(r.compare_exchange_weak(q,q&(q-1),memory_order_relaxed))return 64*b+bit;
  }
  nextblock.compare_exchange_weak(b,b+1,memory_order_relaxed);
 }
}


struct alignas(128) Signal{atomic<int> v{0};};
Signal done[16],start;
static inline void give(Signal *s,int i){s->v.store(i,memory_order_release);}
static inline void waiton(Signal *s,int i){while(s->v.load(memory_order_acquire)<i)_mm_pause();}
static uint64_t now(){struct timespec t;need(!clock_gettime(CLOCK_MONOTONIC_RAW,&t));return t.tv_sec*1000000000ull+t.tv_nsec;}

void worker(int id,int cpu){
 if(cpu>=0){cpu_set_t m;CPU_ZERO(&m); CPU_SET(cpu,&m);need(!sched_setaffinity(0,sizeof m,&m));}
 memo=new Store[D/stride+1][R]();init();waiton(&start,1);
 for(;;){
  int idx=claim();
  if(idx>=(int)jobs.size())break;
  out={};int cnt=0,k=0;
  current=idx;
  bool ok=true;
  for(int i=0;i<153;i++)if(work[idx][i]!='*'){
   int b=work[idx][i]-'0';
   if(!apply(k,i+b*N)){ok=false;break;}
   k++;cnt+=b*(i<105);
  }
  if(ok)visit(k,cnt);
  need(out.live==pending[idx].size());
  jobs[idx].result=out;
 }
 delete[] memo;give(done+id,1);
}
int main(int argc,char**argv){
 static_assert(N==153);
 if(argc==2 && strcmp(argv[1],"--table")==0){
  alignas(64) unsigned char x[64],y[64],r[64];
  for(int i=0;i<65536;i+=64){
   for(int j=0;j<64;j++){x[j]=i>>8;y[j]=(i+j)&255;}
   _mm512_store_si512(r,balanced(_mm512_load_si512(x),_mm512_load_si512(y)));
   need(fwrite(r,1,64,stdout)==64);
  }
  return 0;
 }
 need(argc==3);
 workers=atoi(argv[1]);budget=strtoull(argv[2],nullptr,10);
 need(workers>0&&workers<=16&&budget>0);
#ifdef CORE_LIMIT
 maxCore=CORE_LIMIT;
#else
 maxCore=105;
#endif
 need(maxCore>=1 && maxCore<=105 && budget<=10000000000ULL);
 for(int i=0;i<R+3;i++)for(int j=0;j<R+3;j++){
  int64_t v;need(fread(&v,8,1,stdin)==1&&abs(v)<(I(2)<<48));A[i][j]=ldexp(double(v),-48);
 }
 Pattern pat{};
 while(scanf("%153s",pat.data())==1){
  need(strlen(pat.data())==153);
  for(int i=0;i<153;i++)need(pat[i]=='*'||pat[i]=='1'||pat[i]=='0');
  jobs.push_back({int(jobs.size()),{}});work.push_back(pat);
 }
 pending.resize(jobs.size());
 cpu_set_t cpus;need(!sched_getaffinity(0,sizeof cpus,&cpus));
 vector<int> avail;for(int i=0;i<CPU_SETSIZE;i++)if(CPU_ISSET(i,&cpus))avail.push_back(i);
 need(jobs.size()<=65536);
 for(int i=0;i<(int)jobs.size();i+=64){
  int n=min(64,int(jobs.size())-i);remaining[i/64].store(~0ULL>>(64-n));
 }
 vector<thread> ts;
 for(int i=0;i<workers;i++)ts.emplace_back(worker,i,i<(int)avail.size()?avail[i]:-1);
 auto t=now();give(&start,1);
 for(int i=0;i<workers;i++)ts[i].join();
 for(int i=0;i<workers;i++)waiton(done+i,1);
 fprintf(stderr,"elapsed %.4f\n",(now()-t)*1.e-9);
 for(auto&j:jobs)printf("j %d %lu %lu %d %d 0\n",j.code,j.result.visits,j.result.live,j.result.peak,j.result.small);
 for(int i=0;i<(int)jobs.size();i++)
  for(const auto &p:pending[i])printf("p %d %s\n",i,p.data());
}
