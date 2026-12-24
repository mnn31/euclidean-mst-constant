// Second replay program for the frozen 8-move search, written separately, from sections 2 to 7 of NOTE.md only.
// It shares no code with ../replay.cpp.
// Fixed point with 60 fractional bits, every product and sum rounded UP. Usage: chk search.txt nodes.txt NB out.txt [nodefirst nodelast]
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
const int N=24,S=12,H=288,M=H*H,XN=48,MOVES=8; const int FR=60; const u64 ONE=1ULL<<FR; const int INF=1<<29;
i64 L[2000],U[2000];
static inline u64 mulup(u64 a,u64 b){u128 p=(u128)a*b; return (u64)((p+((((u128)1)<<FR)-1))>>FR);}
int main(int argc,char**argv){
  // ---- tables L,U: 128 H h(l/H) = sqrt(16384 (H^2-l^2))
  for(int l=0;l<2000;l++){ if(l>=H){L[l]=U[l]=0;continue;} i64 v=16384LL*(H*(i64)H-(i64)l*l); i64 r=(i64)sqrtl((long double)v); while(r*r>v)r--; while((r+1)*(r+1)<=v)r++; L[l]=r; U[l]=(r*r==v)?r:r+1; }
  // ---- read search file
  ifstream in(argv[1]); string tok; in>>tok; // SEARCH
  string hdr; getline(in,hdr);
  string line; vector<int> pi1; map<pair<int,int>,vector<int>> pi2, piO;
  while(getline(in,line)){ if(line.empty())continue; istringstream ss(line); string k; ss>>k;
    if(k=="F1"){int n;ss>>n;pi1.resize(n);for(int x=0;x<n;x++)ss>>pi1[x];}
    else if(k=="L"){int m1,m2,c,d,n;ss>>m1>>m2>>c>>d>>n;vector<int>v(n);for(int x=0;x<n;x++)ss>>v[x];
      if(m1==2&&m2==2)pi2[{c,d}]=v; else if(m1==3&&m2==8)piO[{c,d}]=v; else {fprintf(stderr,"bad L line\n");return 1;}}
    else {fprintf(stderr,"bad line %s\n",k.c_str());return 1;} }
  fprintf(stderr,"header:%s | pi1 %zu, pi2 %zu, piO %zu\n",hdr.c_str(),pi1.size(),pi2.size(),piO.size());
  // ---- verify permutations against candidate sets (section 2)
  auto inK=[&](int c,int i,int j){return i>=0&&i<XN&&j>=0&&j<N&&(abs(c-i)+1)*(abs(c-i)+1)+(j+1)*(j+1)<=N*N;};
  { set<int> R1; for(int i=0;i<H;i++)for(int j=0;j<H;j++) if((i+1)*(i+1)+(j+1)*(j+1)<=H*H) R1.insert(i*H+j);
    set<int> P(pi1.begin(),pi1.end()); if(P!=R1||P.size()!=pi1.size()){fprintf(stderr,"pi1 not a permutation of R1\n");return 1;} }
  int n2labels=0;
  for(int c=0;c<XN;c++)for(int d=0;d<N;d++){
    if(c*c+d*d<N*N){ set<int> R; for(int i=0;i<XN;i++)for(int j=0;j<N;j++) if(inK(c,i,j)&&i*i+(d+j)*(d+j)>=N*N) R.insert(i*N+j);
      auto it=pi2.find({c,d});
      if(R.empty()){ if(it!=pi2.end()&&!it->second.empty()){fprintf(stderr,"pi2 for empty R2\n");return 1;} }
      else { if(it==pi2.end()){fprintf(stderr,"missing pi2 %d %d\n",c,d);return 1;} set<int>P(it->second.begin(),it->second.end());
        if(P!=R||P.size()!=it->second.size()){fprintf(stderr,"pi2 %d %d bad\n",c,d);return 1;} n2labels++; } }
    set<int> K; for(int i=0;i<XN;i++)for(int j=0;j<N;j++) if(inK(c,i,j)) K.insert(i*N+j);
    auto it=piO.find({c,d}); if(it==piO.end()){fprintf(stderr,"missing piO %d %d\n",c,d);return 1;}
    set<int>P(it->second.begin(),it->second.end()); if(P!=K||P.size()!=it->second.size()){fprintf(stderr,"piO %d %d bad\n",c,d);return 1;} }
  for(auto&kv:pi2) if(kv.first.first*kv.first.first+kv.first.second*kv.first.second>=N*N){fprintf(stderr,"pi2 label outside\n");return 1;}
  fprintf(stderr,"permutations verified (%d move-2 labels)\n",n2labels);
  // ---- ranks
  const int NL=XN*N, NC=XN*N;
  vector<int> rankO((size_t)NL*NC,INF), rank2((size_t)NL*NC,INF);
  for(auto&kv:piO){int lab=kv.first.first*N+kv.first.second; for(size_t r=0;r<kv.second.size();r++) rankO[(size_t)lab*NC+kv.second[r]]=r;}
  for(auto&kv:pi2){int lab=kv.first.first*N+kv.first.second; for(size_t r=0;r<kv.second.size();r++) rank2[(size_t)lab*NC+kv.second[r]]=r;}
  // ---- probe areas
  auto farea=[&](const i64*a,int i,int j,int s){ // s=1 fine (move 1), s=S coarse; returns floor(sum/128)
    i64 sum=0; for(int l=0;l<H;l++){ i64 b=L[l+1+s*(i+1)]; i64 v=128LL*s*j+b-a[l]; if(v<0)v=0; sum+=min(2*b,v);} return sum/128; };
  // f table for moves >= 3: key (a'<=N, c'<=N, d<N, E<=N), cells i<N,j<N
  const int KA=N+1; size_t nkeys=(size_t)KA*KA*N*KA; vector<int> ftab(nkeys*N*N);
  long long fmax=0;
  #pragma omp parallel for schedule(dynamic) reduction(max:fmax)
  for(long long key=0;key<(long long)nkeys;key++){
    int E=key%KA; long long r=key/KA; int d=r%N; r/=N; int cc=r%KA; int aa=r/KA;
    i64 a[H]; for(int l=0;l<H;l++) a[l]=max({U[l+S*cc],U[l+S*aa]-128LL*S*d,U[l]-128LL*S*E});
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){int f=farea(a,i,j,S); ftab[key*N*N+i*N+j]=f; if(f>fmax)fmax=f;}
  }
  fprintf(stderr,"f table done, max f = %lld (2M = %d)\n",fmax,2*M); if(fmax>2*M) return 1;
  // move 2 areas per label/cell, move 1 areas
  map<pair<int,int>,vector<int>> f2;
  for(auto&kv:pi2){int c=kv.first.first,d=kv.first.second; i64 a[H]; for(int l=0;l<H;l++) a[l]=max(U[l+S*c],U[l]-128LL*S*d);
    vector<int> v; for(int cell:kv.second){int i=cell/N,j=cell%N; int f=(i<N)?farea(a,i,j,S):0; if(f>2*M)return 1; v.push_back(f);} f2[kv.first]=v;}
  vector<int> f1(pi1.size()); { i64 a[H]; for(int l=0;l<H;l++) a[l]=U[l]; for(size_t k=0;k<pi1.size();k++){int i=pi1[k]/H,j=pi1[k]%H; f1[k]=farea(a,i,j,1);} }
  // ---- nodes
  vector<array<u64,4>> nodes; { ifstream nf(argv[2]); u64 i,q,gc,gf; while(nf>>i>>q>>gc>>gf) nodes.push_back({i,q,gc,gf}); }
  int NB=atoi(argv[3]); int n0=argc>5?atoi(argv[5]):1, n1=argc>6?atoi(argv[6]):(int)nodes.size();
  FILE*out=fopen(argv[4],"a");
  const size_t NS=(size_t)NL*NL; const int PMAX=4*M;
  for(int nb0=n0;nb0<=n1;nb0+=NB){
    int nb=min(NB,n1-nb0+1);
    vector<u64> p((size_t)nb*PMAX), Bc(nb), Bf(nb);
    for(int z=0;z<nb;z++){ auto&nd=nodes[nb0-1+z]; u64*pp=&p[(size_t)z*PMAX]; pp[0]=ONE; for(int n=1;n<PMAX;n++) pp[n]=mulup(pp[n-1],nd[1]); Bc[z]=ONE-nd[2]; Bf[z]=ONE-nd[3];
      if(Bc[z]>=(1ULL<<57)){fprintf(stderr,"B too large\n");return 1;} }
    vector<u64> Vn(NS*nb,ONE), Vc(NS*nb);
    long long entries=0; int nmax=0;
    for(int m=MOVES;m>=3;m--){
      const vector<int>&rk=(m-1==2)?rank2:rankO;
      #pragma omp parallel for schedule(dynamic,64) reduction(+:entries) reduction(max:nmax)
      for(long long st=0;st<(long long)NS;st++){
        int d=st%N; int c=(st/N)%XN; int b=(st/NL)%N; int a=st/((size_t)NL*N);
        int labAB=a*N+b; u64*Vout=&Vc[st*nb];
        int R0=rk[(size_t)labAB*NC+c*N+d];
        if(R0>=INF){ for(int z=0;z<nb;z++)Vout[z]=ONE; continue; }
        const vector<int>&perm=piO.at({c,d});
        size_t key=((((size_t)min(a,N)*KA+min(c,N))*N+d)*KA+min(b+d,N));
        u128 sum[64]; for(int z=0;z<nb;z++)sum[z]=0; int n=0;
        for(int cell:perm){ int i=cell/N,j=cell%N;
          if(b+d+j<N) continue;
          int r1=d+j,r2=d+j+1;
          int k1=(r1<N)?rk[(size_t)labAB*NC+i*N+r1]:INF, k2=(r2<N)?rk[(size_t)labAB*NC+i*N+r2]:INF;
          if(!(k1>R0&&k2>R0)) continue;
          int f=(i<N)?ftab[key*N*N+i*N+j]:0; size_t idx=(size_t)n*S*S+f; size_t dest=((size_t)(c*N+d)*NL+(i*N+j))*nb;
          for(int z=0;z<nb;z++) sum[z]+=mulup(p[(size_t)z*PMAX+idx],Vn[dest+z]);
          n++; }
        entries+=n; if(n>nmax)nmax=n;
        for(int z=0;z<nb;z++){ u128 q=(u128)Bc[z]*sum[z]; u64 add=(u64)((q+((((u128)1)<<FR)-1))>>FR); Vout[z]=p[(size_t)z*PMAX+(size_t)n*S*S]+add; }
      }
      swap(Vn,Vc); fprintf(stderr,"  nodes %d.. layer %d done\n",nb0,m);
    }
    // move 2: V2(c,d)
    vector<u64> V2((size_t)NL*nb,ONE);
    for(auto&kv:pi2){int c=kv.first.first,d=kv.first.second; const vector<int>&perm=kv.second; const vector<int>&fv=f2[kv.first];
      u128 sum[64]; for(int z=0;z<nb;z++)sum[z]=0; int n=perm.size();
      for(int k=0;k<n;k++){int cell=perm[k]; size_t idx=(size_t)k*S*S+fv[k]; size_t dest=((size_t)(c*N+d)*NL+cell)*nb;
        for(int z=0;z<nb;z++) sum[z]+=mulup(p[(size_t)z*PMAX+idx],Vn[dest+z]);}
      entries+=n; if(n>nmax)nmax=n;
      for(int z=0;z<nb;z++){u128 q=(u128)Bc[z]*sum[z]; V2[(size_t)(c*N+d)*nb+z]=p[(size_t)z*PMAX+(size_t)n*S*S]+(u64)((q+((((u128)1)<<FR)-1))>>FR);} }
    // first row
    { u128 sum[64]; for(int z=0;z<nb;z++)sum[z]=0; int n=pi1.size();
      for(int k=0;k<n;k++){int i=pi1[k]/H,j=pi1[k]%H; int lab=(i/S)*N+(j/S); size_t idx=(size_t)k+f1[k];
        for(int z=0;z<nb;z++) sum[z]+=mulup(p[(size_t)z*PMAX+idx],V2[(size_t)lab*nb+z]);}
      entries+=n;
      for(int z=0;z<nb;z++){u128 q=(u128)Bf[z]*sum[z]; u64 W=p[(size_t)z*PMAX+n]+(u64)((q+((((u128)1)<<FR)-1))>>FR);
        fprintf(out,"%d %llu\n",(int)nodes[nb0-1+z][0],(unsigned long long)W); }
      fflush(out); }
    fprintf(stderr,"nodes %d..%d done: row entries %lld, largest coarse row %d\n",nb0,nb0+nb-1,entries,nmax);
  }
  return 0;
}
