// Heuristic only. The Python driver separately checks signs.
#include <bits/stdc++.h>
using namespace std;
constexpr int N=210,D=216;
alignas(64) double raw[N][D],T[N][D],r[D];
int s[N],anchor;
long long count1,count2;
void flip(int k){
 double inv=1/T[k][k];
 for(int j=0;j<N;j++) r[j]=T[k][j]*inv;
 for(int i=0;i<N;i++)if(i!=k){
    double a=T[i][k];
    for(int j=0;j<D;j++)T[i][j]-=r[j]*a;
    T[i][k]=-a*inv;
 }
 for(int j=0;j<N;j++)T[k][j]=r[j];
 T[k][k]=inv;
 s[k]^=1;
}
void printsol(int trial,int mask){
 printf("%d %d %d %.17g %lld %lld ",trial,mask,anchor,T[anchor][anchor]/raw[anchor][anchor],count1,count2);
 for(int i=0;i<N;i++)putchar('0'+(s[i]||i==anchor));
 puts("");fflush(stdout);
}
int main(int argc,char**argv){
 if(argc!=4)return 1;
 if(fread(raw,sizeof(raw),1,stdin)!=1)return 1;
 int trials=atoi(argv[1]),mask=atoi(argv[2]);
 mt19937_64 rng(stoull(argv[3]));
 vector<int>anchors;
 for(int i=0;i<6;i++)if((mask>>i)&1)anchors.push_back(i);
 for(int trial=0;trial<trials;trial++){
    anchor=anchors[trial%anchors.size()];
    memcpy(T,raw,sizeof(T));fill(s,s+N,0);
    for(int i:anchors)if(i!=anchor)flip(i);
    int density=trial==0?0:trial==1?100:15+rng()%78;
    for(int i=6;i<N;i++)if(int(rng()%100)<density)flip(i);
    for(int j=0;j<300;j++){
        double mx=1e-10*fabs(T[anchor][anchor]);int a=-1,b=-1;
        for(int p=6;p<N;p++){
            double y=T[anchor][p]*T[p][anchor]/T[p][p];
            if(y>mx)mx=y,a=p;
            count1++;
        }
        if(a==-1){
            for(int p=6;p<N;p++)for(int q=p+1;q<N;q++){
              double d=T[p][p]*T[q][q]-T[p][q]*T[q][p];
              double num=T[anchor][p]*(T[q][q]*T[p][anchor]-T[p][q]*T[q][anchor])
                        +T[anchor][q]*(T[p][p]*T[q][anchor]-T[q][p]*T[p][anchor]);
              if(num/d>mx)mx=num/d,a=p,b=q;
              count2++;
            }
        }
        if(a==-1)break;
        flip(a);if(b>=0)flip(b);
        if(!(T[anchor][anchor]>0))break;
    }
    printsol(trial,mask);
 }
}
