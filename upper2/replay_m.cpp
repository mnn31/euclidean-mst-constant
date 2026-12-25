// replay_m (replay.cpp with the move loop nest swapped and an exact probe-area table; same output)
// replay: evaluate a frozen leftmost search (search file) at the given nodes with upward-rounded fixed point
// (62 fractional bits). RULES NEW = the search of NOTE.md sections 2 to 5; RULES ERI = Eriksson's five-move search.
// usage: replay NEW|ERI searchfile nodesfile outfile [threads]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <climits>
#include <string>
#include <vector>
#include <set>
#include <algorithm>
#include <fstream>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
const int SH=62; const u64 ONE=1ULL<<SH;
static inline u64 mulup(u64 x,u64 y){ u128 p=(u128)x*y; return (u64)(p>>SH)+(((u64)p&(ONE-1))!=0); }
static inline u64 muldn(u64 x,u64 y){ u128 p=(u128)x*y; return (u64)(p>>SH); }
int N,S,H,XN,MOVES; long long M; bool NEWR; vector<long long> Lh,Uh;
long long isq(long long v){ long long r=(long long)sqrtl((long double)v); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r; }
void die(const char*m){ fprintf(stderr,"REJECT: %s\n",m); exit(2); }
int main(int argc,char**argv){
  NEWR=string(argv[1])=="NEW"; int TH=argc>5?atoi(argv[5]):4;
#ifdef _OPENMP
  omp_set_num_threads(TH);
#else
  (void)TH;
#endif
  ifstream in(argv[2]); string w; in>>w>>w; // SEARCH v1
  in>>w>>N>>w>>S>>w>>XN>>w>>MOVES; H=S*N; M=(long long)H*H;
  if(NEWR && !(XN<=2*N)) die("XN"); if(!NEWR && (XN!=N||MOVES!=5)) die("ERI params");
  int LEN=H+S*(XN+2)+H+8; Lh.assign(LEN,0); Uh.assign(LEN,0);
  for(int l=0;l<=H;l++){ long long v2=(long long)(H*H-l*l)*128*128; long long v=isq(v2); Lh[l]=v; Uh[l]=v+(v*v<v2); }
  // ---- read lists ----
  int m1; in>>w; if(w!="F1") die("F1"); in>>m1; vector<int> F1(m1); for(auto&x:F1) in>>x;
  { set<int> want; for(int i=0;i<H;i++) for(int j=0;j<H;j++) if((i+1)*(i+1)+(j+1)*(j+1)<=H*H) want.insert(i*H+j);
    set<int> got(F1.begin(),F1.end()); if(got!=want || (int)got.size()!=m1) die("F1 not a permutation of R1"); }
  // lists[m][c*N+d]
  vector<vector<vector<int> > > LST(MOVES+2, vector<vector<int> >(XN*N));
  auto cand=[&](int m,int c,int d){ vector<int> v; for(int i=0;i<XN;i++) for(int j=0;j<N;j++){
      if((abs(c-i)+1)*(abs(c-i)+1)+(j+1)*(j+1)>N*N) continue;
      if(m==2){ if(i*i+(d+j)*(d+j)<N*N) continue; } else if(!NEWR){ if(d+j<N) continue; }
      v.push_back(i*N+j);} return v; };
  while(in>>w){ if(w!="L") die("line"); int ma,mb,c,d,n; in>>ma>>mb>>c>>d>>n; vector<int> v(n); for(auto&x:v) in>>x;
    if(ma<2||mb>MOVES||ma>mb||c<0||c>=XN||d<0||d>=N) die("key");
    if(ma==2 && !(c<N && c*c+d*d<N*N)) die("move-2 label");
    auto want=cand(ma,c,d); for(int m=ma;m<=mb;m++){ auto cw=cand(m,c,d); sort(cw.begin(),cw.end()); auto vs=v; sort(vs.begin(),vs.end());
      if(vs!=cw || adjacent_find(vs.begin(),vs.end())!=vs.end()) die("list is not a permutation of the candidate set"); if(!LST[m][c*N+d].empty()) die("dup"); LST[m][c*N+d]=v; } }
  for(int m=2;m<=MOVES;m++) for(int c=0;c<XN;c++) for(int d=0;d<N;d++){ bool need = (m==2)? (c<N && c*c+d*d<N*N) : true;
      if(!NEWR && m>=3 && c>=N) need=false; if(need && LST[m][c*N+d].empty() && !cand(m,c,d).empty()) die("missing list"); }
  // ranks
  int R2N=2*N+2; vector<vector<short> > rk(MOVES+1, vector<short>((size_t)XN*N*XN*R2N, SHRT_MAX));
  for(int m=2;m<=MOVES;m++) for(int cd=0;cd<XN*N;cd++){ auto&L=LST[m][cd]; for(size_t k=0;k<L.size();k++){ int i=L[k]/N,j=L[k]%N; rk[m][(size_t)cd*XN*R2N+i*R2N+j]=k; } }
  // ---- nodes ----
  vector<u64> qhi,qlo,eF; vector<int> nid; { ifstream nf(argv[3]); int i; u64 a,b,c; while(nf>>i>>a>>b>>c){ nid.push_back(i); qhi.push_back(a); qlo.push_back(b); eF.push_back(c);} }
  int NT=qhi.size(); size_t nmax=0; for(int m=2;m<=MOVES;m++) for(auto&L:LST[m]) nmax=max(nmax,L.size());
  size_t NQ=(size_t)S*S*nmax+2*M+2; if((size_t)m1+2*M+2>NQ) NQ=(size_t)m1+2*M+2;
  vector<u64> Q((size_t)NQ*NT), Pc((size_t)NQ*NT); vector<u64> c1(NT), c1f(NT);
  #pragma omp parallel for
  for(int q=0;q<NT;q++){ u64 x=ONE; for(size_t n=0;n<NQ;n++){ Q[n*NT+q]=x; x=mulup(x,qhi[q]); }
    u64 lo=ONE; for(int k=0;k<S*S;k++) lo=muldn(lo,qlo[q]); c1[q]=ONE-lo; c1f[q]=ONE-qlo[q];
    for(size_t n=0;n<NQ;n++) Pc[n*NT+q]=mulup(c1[q],Q[n*NT+q]); }
  fprintf(stderr,"tables ok NT %d NQ %zu nmax %zu\n",NT,NQ,nmax);
  double rho=max((double)nmax/(N*N),(double)m1/M);
  // ---- state values ----
  auto sid=[&](int a,int b,int c,int d)->size_t{ return (((size_t)a*N+b)*XN+c)*N+d; };
  size_t NS = NEWR? (size_t)XN*N*XN*N : (size_t)XN*N;
  vector<u64> Vn(NS*NT,ONE), Vc(NS*NT,ONE);
  auto frs=[&](int i,int j,const long long*env,int s)->long long{ if(i>=N) return 0; long long tot=0;
     for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)*s]; if(!B) break; long long v=128LL*s*j+B-env[l]; if(v>0) tot+=min(2*B,v);} return tot/128; };
  // F[i*N+j] = frs(i,j,env,S) for i < N, all j < N, by difference arrays in j (exact integers)
  auto ftab=[&](const long long*env,long long*F){ vector<long long> sl(N+1),cs(N+1); const long long st=128LL*S;
     for(int i=0;i<N;i++){ fill(sl.begin(),sl.end(),0LL); fill(cs.begin(),cs.end(),0LL);
       for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)*S]; if(!B) break; long long e=env[l];
         long long j0=(B-e>0)?0:((e-B)/st+1), j1=(e+B+st-1)/st; if(j0>N) j0=N; if(j1>N) j1=N;
         sl[j0]+=1; sl[j1]-=1; cs[j0]+=B-e; cs[j1]-=B-e; cs[j1]+=2*B; }
       long long a=0,c=0; for(int j=0;j<N;j++){ a+=sl[j]; c+=cs[j]; F[i*N+j]=(st*j*a+c)/128; } } };
  long long nchk=0;
  long long pairs_tot=0; long long fmaxv=0;
  for(int m=MOVES;m>=3;m--){
    fill(Vc.begin(),Vc.end(),ONE); long long pairs=0;
    if(NEWR){
      // same values as replay.cpp: each output state is computed by the same sum in the same cell order; only the
      // loop nest is swapped (c,d outer) and the probe areas come from an exact integer table (checked below).
      #pragma omp parallel for schedule(dynamic) reduction(+:pairs,nchk) reduction(max:fmaxv)
      for(int cd=0;cd<XN*N;cd++){ int c=cd/N,d=cd%N;
        vector<long long> env(H), F((size_t)N*N); vector<u64> acc(NT);
        for(int ab=0;ab<XN*N;ab++){ int a=ab/N,b=ab%N; if(m==3 && !(a<N && a*a+b*b<N*N)) continue;
          const short*Rp=&rk[m-1][(size_t)ab*XN*R2N]; short rc=Rp[c*R2N+d]; if(rc==SHRT_MAX) continue;
          int E=min(b+d,N); for(int l=0;l<H;l++) env[l]=max(max(Uh[l+S*c],Uh[l+S*a]-128LL*S*d),Uh[l]-128LL*S*E);
          ftab(env.data(),F.data());
          if((ab*31+cd)%997==0){ for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(F[i*N+j]!=frs(i,j,env.data(),S)) die("probe table mismatch"); nchk++; }
          fill(acc.begin(),acc.end(),0ULL); int k=0;
          for(int cell: LST[m][c*N+d]){ int i=cell/N,j=cell%N;
            if(b+d+j<N) continue; short r1=Rp[i*R2N+d+j], r2=Rp[i*R2N+d+j+1];
            if(r1<=rc || r2<=rc) continue;            // SHRT_MAX means not in the list
            long long f=(i<N)?F[i*N+j]:0; fmaxv=max(fmaxv,f); size_t n=(size_t)S*S*k+f;
            const u64*P=&Pc[n*NT]; const u64*vv=&Vn[sid(c,d,i,j)*NT];
            for(int q=0;q<NT;q++) acc[q]+=mulup(P[q],vv[q]); k++; }
          pairs+=k; u64*out=&Vc[sid(a,b,c,d)*NT]; const u64*E0=&Q[(size_t)S*S*k*NT];
          for(int q=0;q<NT;q++) out[q]=E0[q]+acc[q]; } }
    } else {
      #pragma omp parallel for schedule(dynamic) reduction(+:pairs) reduction(max:fmaxv)
      for(int cd=0;cd<XN*N;cd++){ int c=cd/N,d=cd%N; vector<long long> env(H); vector<u64> acc(NT,0);
        for(int l=0;l<H;l++) env[l]=Uh[l]; int k=0;
        for(int cell: LST[m][cd]){ int i=cell/N,j=cell%N; long long f=frs(i,j,env.data(),S); fmaxv=max(fmaxv,f); size_t n=(size_t)S*S*k+f;
          const u64*P=&Pc[n*NT]; const u64*vv=&Vn[(size_t)cell*NT]; for(int q=0;q<NT;q++) acc[q]+=mulup(P[q],vv[q]); k++; }
        pairs+=k; u64*out=&Vc[(size_t)cd*NT]; const u64*E0=&Q[(size_t)S*S*k*NT]; for(int q=0;q<NT;q++) out[q]=E0[q]+acc[q]; }
    }
    swap(Vn,Vc); pairs_tot+=pairs; fprintf(stderr,"move %d pairs %lld table checks %lld\n",m,pairs,nchk);
  }
  // move 2
  vector<u64> V2((size_t)N*N*NT,ONE);
  #pragma omp parallel for schedule(dynamic) reduction(max:fmaxv)
  for(int cd=0;cd<N*N;cd++){ int c=cd/N,d=cd%N; if(c*c+d*d>=N*N) continue; vector<long long> env(H); vector<u64> acc(NT,0);
    for(int l=0;l<H;l++) env[l]=max(Uh[l+S*c],Uh[l]-128LL*S*d); int k=0;
    for(int cell: LST[2][c*N+d]){ int i=cell/N,j=cell%N; long long f=frs(i,j,env.data(),S); fmaxv=max(fmaxv,f); size_t n=(size_t)S*S*k+f;
      const u64*P=&Pc[n*NT]; const u64*vv= NEWR? &Vn[sid(c,d,i,j)*NT] : &Vn[(size_t)cell*NT];
      for(int q=0;q<NT;q++) acc[q]+=mulup(P[q],vv[q]); k++; }
    u64*out=&V2[(size_t)cd*NT]; const u64*E0=&Q[(size_t)S*S*k*NT]; for(int q=0;q<NT;q++) out[q]=E0[q]+acc[q]; }
  // move 1 (fine)
  vector<long long> ff(m1); { vector<long long> env(H); for(int l=0;l<H;l++) env[l]=Uh[l];
    #pragma omp parallel for
    for(int k=0;k<m1;k++){ int i=F1[k]/H,j=F1[k]%H; long long tot=0; for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)]; if(!B)break; long long v=128LL*j+B-env[l]; if(v>0) tot+=min(2*B,v);} ff[k]=tot/128; } }
  FILE*O=fopen(argv[4],"w");
  for(int q=0;q<NT;q++){ u64 acc=0; for(int k=0;k<m1;k++){ int i=F1[k]/H,j=F1[k]%H; size_t n=(size_t)k+ff[k];
      u64 P=mulup(c1f[q],Q[n*NT+q]); acc+=mulup(P,V2[(size_t)((i/S)*N+j/S)*NT+q]); }
    u64 W=Q[(size_t)m1*NT+q]+acc; u64 F=mulup(eF[q],mulup(W,W)); fprintf(O,"%d %llu %llu\n",nid[q],W,F); }
  fprintf(O,"# pairs %lld nmax %zu m1 %d rho %.6f fmax %lld\n",pairs_tot,nmax,m1,rho,fmaxv); fclose(O);
  fprintf(stderr,"done rho %.6f\n",rho);
}
