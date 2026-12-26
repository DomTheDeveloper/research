#include <algorithm>
#include <iostream>
#include <cmath>
#include <cstdint>
#include <limits>
#include <cfenv>
#include <ctime>
#include <cstdlib>
#include <iomanip>
// Build without fast math or contraction. The loop order of each dot product matters.
using namespace std;
constexpr int n=105,r=n*2,M=216;
constexpr double step=0x1p-25;
using I=int64_t;
struct Mat{double a,b,c,d,e,f;};
struct alignas(64) State{
 double h[M],z[3][M],w[M];Mat B;
};
State L[108];
alignas(64) double A[M][M];
I visits[106],nm=0,hist[106][106];
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
int depth,pre[6],m,limit;
#ifdef EXPORT
int path[106],remaining;
string ignorePrefix;
#endif
string prefix;int lengthFixed;
void check(bool v){if(!v)abort();}
bool closed(Mat H){
 double a=.0625-H.a-0x1p-37,b=-H.b,c=-H.c,d=.0625-H.d-0x1p-37,e=-H.e,f=.0625-H.f-0x1p-37;
 return a>0&&a*d-b*b>1.e-15 && a*(d*f-e*e)-b*(b*f-e*c)+c*(b*e-d*c)>1.e-16;
}
Mat child(Mat B,double a,double b,double c){
 return {B.a+step-a*a,B.b-a*b,B.c-a*c,B.d+step-b*b,B.e-b*c,B.f+step-c*c};
}
// A successful single test rules out that flag regardless of every other flag.
void leaf(int k,int pos){
 auto &s=L[k];
 int count=0;
#ifdef EXPORT
 string flags(n,'*');
 for(int i=0;i<k;i++)flags[path[i]%n]=path[i]>=n?'1':'0';
#endif
 for(int i=0;i<n;i++)if(s.w[i]>0){
   int mask=0;
   for(int l=i;l<r;l+=n){
    double a=1./sqrt(max(0x1p-16,s.w[l]));
    bool ok=closed(child(s.B,a*s.z[0][l],a*s.z[1][l],a*s.z[2][l]));
#ifdef EXPORT
    if(ok)flags[i]=l<n?'1':'0';
#endif
    mask+=ok;pos+=(ok && l<n);
   }
   if(mask==2)return;
   count+=mask;
 }
 check(k+count<=n && pos<=k+count);
 hist[k+count][pos]++;
#ifdef EXPORT
 if(ignorePrefix.size()){
    bool contained=true;
    for(int i=0;i<n;i++)if(ignorePrefix[i]!='*' && flags[i]!=ignorePrefix[i])contained=false;
    if(contained)return;
 }
 cout<<flags<<endl;
 if(--remaining==0)exit(0);
#endif
}
// A heuristic only. Project the three columns onto an approximate top
// eigenvector. Select a free flag with a large predicted reduction.
int select(int k){
 auto &s=L[k];
 Mat m=s.B;
 double v=m.a>=max(m.d,m.f),w=m.d>m.a&&m.d>=m.f,h=1-v-w;
 for(int i=0;i<5;i++){
   double x=m.a*v+m.b*w+m.c*h,y=m.b*v+m.d*w+m.e*h,z=m.c*v+m.e*w+m.f*h;
   v=x*8;w=y*8;h=z*8;
 }
 double best=-1;int j=-1;
 alignas(64) double scores[M];
 for(int l=0;l<r;l++){
  double z=s.z[0][l]*v+s.z[1][l]*w+s.z[2][l]*h;
  scores[l]=z*z/max(1.e-16,s.w[l]);
 }
 for(int i=0;i<n;i++){
   double q=max(scores[i],scores[i+n]);
   if(q>best && s.w[i]>0){best=q;j=i;}
 }
 check(j>=0);
 return j;
}
// Reconstruct one cross-column from its previous rank-one corrections.
// The diagonal and the last three coordinates are kept separately.
void extend(int k,int i,State&s,State&t,double q,double a,double b,double c){
 auto h=t.h;
 copy(A[i],A[i]+M,h);
 for(int p=1;p<=k;p++){
    auto &u=L[p];double v=u.h[i];
    for(int j=0;j<M;j++)h[j]-=v*u.h[j];
 }
 for(int j=0;j<M;j++){
    double v=s.w[j]>0?h[j]*q:0.;
    h[j]=v;
    t.w[j]=s.w[j]+step-v*v;
    t.z[0][j]=s.z[0][j]-a*v;
    t.z[1][j]=s.z[1][j]-b*v;
    t.z[2][j]=s.z[2][j]-c*v;
 }
 int j=i%n;
 t.w[j]=t.w[j+n]=-1;
}
// The first six flags are fixed in symmetry representatives. An m-bit job
// then fixes the next m answers, following the same deterministic tree.
void visit(int k,int pos){
 auto &s=L[k],&t=L[k+1];
 if(k==depth)return leaf(k,pos);
 if(k<6){
  int i=k+pre[k]*n;
  double q=1./sqrt(max(0x1p-16,s.w[i]));
  double a=s.z[0][i]*q,b=s.z[1][i]*q,c=s.z[2][i]*q;
  t.B=child(s.B,a,b,c);
  if(closed(t.B))return;
#ifdef EXPORT
  path[k]=i;
#endif
  extend(k,i,s,t,q,a,b,c);
  return visit(k+1,pos+pre[k]);
 }
 visits[k]++;
 int j=select(k);
 if(k<lengthFixed)check(prefix[j]!='*');
 for(int i=j;i<r;i+=n){if(k<6+m&&((i>=n)!=((limit>>(k-6))&1)))continue;
  if(k<lengthFixed&&prefix[j]-'0'!=i/n)continue;
  double q=1./sqrt(max(0x1p-16,s.w[i]));
  double a=s.z[0][i]*q,b=s.z[1][i]*q,c=s.z[2][i]*q;
  t.B=child(s.B,a,b,c);
  if(closed(t.B))continue;
#ifdef EXPORT
  path[k]=i;
#endif
  extend(k,i,s,t,q,a,b,c);
  visit(k+1,pos+(i>=n));
 }

}
int main(int argc,char**argv){
#ifdef EXPORT
 check(argc==6||argc==7);remaining=atoi(argv[5]);
 if(argc==7){ignorePrefix=argv[6];check(ignorePrefix.size()==105);}
#else
 check(argc==5||argc==6);
 if(argc==6){
   prefix=argv[5];check(prefix.size()==105);
   for(char c:prefix){check(c=='0'||c=='1'||c=='*');lengthFixed+=c!='*';}
 }
#endif
 check(fegetround()==FE_TONEAREST);
 depth=atoi(argv[1]);check(20<=depth && depth<=55);
 for(int i=0;i<r+3;i++)for(int j=0;j<r+3;j++){I x;check(bool(cin>>x) && x>-(I(2)<<48) && x<(I(2)<<48));A[i][j]=ldexp(double(x),-48);}
 for(int i=0;i<r;i++){L[0].w[i]=A[i][i];for(int j=0;j<3;j++)L[0].z[j][i]=A[i][j+r];}
 L[0].B={A[r][r],A[r][r+1],A[r][r+2],A[r+1][r+1],A[r+1][r+2],A[r+2][r+2]};
 int mask=atoi(argv[2]);m=atoi(argv[3]);limit=atoi(argv[4]);
 check(0<=mask && mask<64 && 0<=m && m<=12 && 0<=limit && limit<(1<<m));
 for(int j=0;j<6;j++)pre[j]=(mask>>j)&1;
 if(lengthFixed){
   check(lengthFixed>=6+m&&lengthFixed<=depth);
   for(int j=0;j<6;j++)check(prefix[j]-'0'==pre[j]);
 }
 visit(0,0);
#ifdef EXPORT
 return 0;
#endif
 for(auto t:visits)nm+=t;
 cout<<nm<<'\n';
 for(int i=0;i<=n;i++)for(int j=0;j<=i;j++)
    if(hist[i][j])cout<<i<<' '<<j<<' '<<hist[i][j]<<'\n';
}
