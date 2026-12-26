// Parallel degree-22 projection search. Compile without fast math or implicit contraction.
// Clock, cache-separated release/acquire flags and worker placement adapted from Forge 3.7.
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
#ifdef OUTER
constexpr int N=210,R=420,M=432,D=211;
#else
constexpr int N=153,R=306,M=312,D=154;
#endif
constexpr double delta=0x1p-25;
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
const char *cube=nullptr;
int pick(int k){
 if(k<6&&!cube&&N==153)return k;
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
 double best=-1;int j=-1;
 for(int i=0;i<153;i++){
  double q=scores[i]+scores[i+N];
  if(q>best && s.w[i]>0){best=q;j=i;}
 }
 return j;
}
inline void column(int k,int i,double * __restrict g){
#ifdef SCALAR
 copy(A[i],A[i]+M,g);
 for(int p=0;p<k;p++)
  for(int j=0;j<M;j++)g[j]=fma(-H[p][i],H[p][j],g[j]);
#else
 for(int j=0;j<M;j+=M/3){
  __m512d a[M/24];
  #pragma GCC unroll 18
  for(int l=0;l<M/24;l++)a[l]=_mm512_load_pd(A[i]+j+8*l);
  for(int p=0;p<k;p++){
   __m512d f=_mm512_set1_pd(H[p][i]);
   #pragma GCC unroll 18
   for(int l=0;l<M/24;l++)a[l]=_mm512_fnmadd_pd(f,_mm512_load_pd(H[p]+j+8*l),a[l]);
  }
  #pragma GCC unroll 18
  for(int l=0;l<M/24;l++)_mm512_store_pd(g+j+8*l,a[l]);
 }
#endif
}
bool apply(int k,int i,bool only=false){
 auto&s=L[k],&t=L[k+1];
 need(s.w[i]>0);
 double q=1./sqrt(max(0x1p-16,s.w[i]));
 double x=s.x[i]*q,y=s.y[i]*q,z=s.z[i]*q;
 t.b=child(s.b,x,y,z);
 if(good(t.b))return false;
 if(only)return true;
 path[k]=i;
 auto g=H[k];
 column(k,i,g);
 for(int j=0;j<M;j++){
  double v=s.w[j]>0?g[j]*q:0.;
  g[j]=v;t.w[j]=s.w[j]+delta-v*v;
  t.x[j]=s.x[j]-v*x;t.y[j]=s.y[j]-v*y;t.z[j]=s.z[j]-v*z;
 }
 t.w[i%N]=t.w[i%N+N]=-1;
 return true;
}
int depth,seedbits;
struct Result{
 I visits=0,live=0;int peak=0,small=154;
 long double mass=0;
};
thread_local Result out;
thread_local I hist[D][D];
thread_local int key;
void leaf(int k,int ones){
 int fixed=k;
 auto&s=L[k];
 for(int i=0;i<153;i++)if(s.w[i]>0){
  bool l=apply(k,i,true),r=apply(k,i+N,true);
  if(!l&&!r)return;
  if(!l||!r){fixed++;ones+=!l;}
 }
 need(fixed<=N&&ones<=fixed);
 out.live++;
 hist[fixed][ones]++;
 out.small=min(out.small,ones);
 out.mass+=ldexpl(1.,-fixed);
}
#ifdef QUEUE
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
#endif
void visit(int k,int ones){
#ifdef QUEUE
 if(k==153||out.visits>=budget){save_frontier(k);return;}
#endif
 need(++out.visits!=0);
 out.peak=max(k,out.peak);
 if(k>=depth){
  if(N==210){out.live++;return;}
  leaf(k,ones);return;
 }
#ifdef OUTER
 if(out.visits>1000000000ULL){out.live++;return;}
#endif
 int i=pick(k);if(i<0){out.live++;return;}
 for(int l=i;l<R;l+=N)if(apply(k,l))visit(k+1,ones+(l>=N));
}
struct Job{int code;Result result;};
int workers;
atomic<int> nextjob(0);
vector<Job> jobs;
vector<array<char,106>> bits;
struct alignas(128) Signal{atomic<int> v{0};};
Signal done[16],start;
static inline void give(Signal *s,int i){s->v.store(i,memory_order_release);}
static inline void waiton(Signal *s,int i){while(s->v.load(memory_order_acquire)<i)_mm_pause();}
static uint64_t now(){struct timespec t;need(!clock_gettime(CLOCK_MONOTONIC_RAW,&t));return t.tv_sec*1000000000ull+t.tv_nsec;}
I totals[16][D][D];
void worker(int id,int cpu){
 if(cpu>=0){cpu_set_t m;CPU_ZERO(&m); CPU_SET(cpu,&m);need(!sched_setaffinity(0,sizeof m,&m));}
 init();waiton(&start,1);
 for(;;){
  int idx=nextjob.fetch_add(1);
  if(idx>=(int)jobs.size())break;
  key=jobs[idx].code;out={};
  int cnt=0,k=0;
  if(N==210){
   bool ok=true;
   for(int i=105;i<N;i++)if(bits[idx][i-105]=='0'){
    if(!apply(k,i)){ok=false;break;}
    k++;
   }
   if(ok)visit(k,0);
   jobs[idx].result=out;
   continue;
  }
#ifdef QUEUE
  current=idx;
  bool ok=true;
  for(int i=0;i<153;i++)if(work[idx][i]!='*'){
   int b=work[idx][i]-'0';
   if(!apply(k,i+b*N)){ok=false;break;}
   k++;cnt+=b;
  }
  if(ok)visit(k,cnt);
  need(out.live==pending[idx].size());
  jobs[idx].result=out;
  continue;
#endif
  if(cube){
   bool ok=true;
   for(int i=0;i<153;i++)if(cube[i]!='*'){
    int b=cube[i]-'0';
    if(!apply(k,i+b*N)){ok=false;break;}
    k++;cnt+=b;
   }
   if(ok)visit(k,cnt);
   jobs[idx].result=out;
   continue;
  }
  for(;k<seedbits;k++){
   int j=pick(k),b=(key>>k)&1;
   need(j>=0);
   if(!apply(k,j+b*N))break;
   cnt+=b;
  }
  if(k==seedbits)visit(k,cnt);
  jobs[idx].result=out;
 }
 memcpy(totals[id],hist,sizeof hist);
 give(done+id,1);
}
int main(int argc,char**argv){
#ifdef QUEUE
 static_assert(N==153);
 need(argc==3);
 workers=atoi(argv[1]);budget=strtoull(argv[2],nullptr,10);
 need(workers>0&&workers<=16&&budget>0);
 seedbits=6;depth=153;cube="queue"; // Always let pick() score the free labels.
#else
 need(argc==4||argc==5);
 if(argc==5){
  cube=argv[4];need(strlen(cube)==153);
  for(int i=0;i<153;i++)need(cube[i]=='*'||cube[i]=='0'||cube[i]=='1');
 }
 workers=atoi(argv[1]);depth=atoi(argv[2]);seedbits=atoi(argv[3]);
 need(1<=workers&&workers<=16&&seedbits>=6&&seedbits<=29&&depth>=seedbits&&depth<=N-1);
#endif
 for(int i=0;i<R+3;i++)for(int j=0;j<R+3;j++){
  int64_t v;need(fread(&v,8,1,stdin)==1&&abs(v)<(I(2)<<48));A[i][j]=ldexp(double(v),-48);
 }
 int key;
#ifdef QUEUE
 Pattern pat{};
 while(scanf("%153s",pat.data())==1){
  need(strlen(pat.data())==153);
  for(int i=0;i<153;i++)need(pat[i]=='*'||pat[i]=='1'||pat[i]=='0');
  jobs.push_back({int(jobs.size()),{}});work.push_back(pat);
 }
 pending.resize(jobs.size());
#else
 if(N==210){
  array<char,106> w;
  while(scanf("%105s",w.data())==1){
   need(strlen(w.data())==105);
   for(int i=0;i<105;i++)need(w[i]=='0'||w[i]=='1');
   jobs.push_back({int(jobs.size()),{}});bits.push_back(w);
  }
 }else while(scanf("%d",&key)==1){need(key>=0&&key<(1<<seedbits));jobs.push_back({key,{}});}
#endif
 cpu_set_t cpus;need(!sched_getaffinity(0,sizeof cpus,&cpus));
 vector<int> avail;for(int i=0;i<CPU_SETSIZE;i++)if(CPU_ISSET(i,&cpus))avail.push_back(i);
 vector<thread> ts;
 for(int i=0;i<workers;i++)ts.emplace_back(worker,i,i<(int)avail.size()?avail[i]:-1);
 auto t=now();give(&start,1);
 for(int i=0;i<workers;i++)ts[i].join();
 for(int i=0;i<workers;i++)waiton(done+i,1);
 fprintf(stderr,"elapsed %.4f\n",(now()-t)*1.e-9);
 for(auto&j:jobs)printf("j %d %lu %lu %d %d %.12Lg\n",j.code,j.result.visits,j.result.live,j.result.peak,j.result.small,j.result.mass);
#ifdef QUEUE
 for(int i=0;i<(int)jobs.size();i++)
  for(const auto &p:pending[i])printf("p %d %s\n",i,p.data());
#endif
 for(int i=0;i<D;i++)for(int j=0;j<=i;j++){
  I v=0;for(int p=0;p<workers;p++)v+=totals[p][i][j];
  if(v)printf("h %d %d %lu\n",i,j,v);
 }
}
