// gen: build a search file for the 109a leftmost search at a general mesh (floating point, NOT rigorous; the
// search file is a free choice and is certified separately by replay). Orders as dp5 with one pass at t0:
// lists of moves 2..MOVES by probe area (e^{-t0 f/M} ascending, ties by cell index); move 1 by e^{-t0 f/M} V2(t0).
// Also prints the float W(t0). usage: gen N S XN MOVES t0 outfile [threads]
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int N,S,H,XN,MOVES; double M,t0; const int INF=32767; vector<long long> Lh,Uh;
int main(int argc,char**argv){
  N=atoi(argv[1]);S=atoi(argv[2]);XN=atoi(argv[3]);MOVES=atoi(argv[4]);t0=atof(argv[5]); if(argc>7) omp_set_num_threads(atoi(argv[7]));
  H=S*N; M=double(H)*H; int LEN=H+S*(XN+2)+H+8; Lh.assign(LEN,0);Uh.assign(LEN,0);
  for(int l=0;l<=H;l++){ long long v2=(long long)(H*H-l*l)*128*128; long long v=(long long)floor(sqrt((double)v2)); while(v*v>v2)v--; while((v+1)*(v+1)<=v2)v++; Lh[l]=v; Uh[l]=v+(v*v<v2);}
  const double dl=double(S*S)/M; const size_t NS=(size_t)XN*N*XN*N; const int R2N=2*N+2;
  auto sid=[&](int a,int b,int c,int d)->size_t{return (((size_t)a*N+b)*XN+c)*N+d;};
  auto fresh=[&](int i,int j,const long long*env)->double{ if(i>=N) return 0; long long tot=0;
     for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)*S]; if(!B)break; long long v=128LL*S*j+B-env[l]; if(v>0) tot+=min(2*B,v);} return floor(tot/128.0);};
  // fast table F[i*N+j] for i<N, all j<N (exactly equal to fresh)
  auto ftab=[&](const long long*env,long long*F){ long long sl[64*2+2],cs[64*2+2]; long long st=128LL*S;
     for(int i=0;i<N;i++){ for(int j=0;j<=N;j++){sl[j]=0;cs[j]=0;}
       for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)*S]; if(!B)break; long long e=env[l];
         long long j0 = (B-e>0)?0:((e-B)/st+1); long long j1=(e+B+st-1)/st; if(j0>N) j0=N; if(j1>N) j1=N;
         sl[j0]+=1; sl[j1]-=1; cs[j0]+=B-e; cs[j1]-=B-e; cs[j1]+=2*B; }
       long long a=0,c=0; for(int j=0;j<N;j++){ a+=sl[j]; c+=cs[j]; F[i*N+j]=(st*j*a+c)/128; } } };
  vector<vector<int>> candO(XN*N), cand2(N*N); vector<vector<double>> frO(XN*N), fr2(N*N);
  { vector<long long> env(H);
    for(int c=0;c<XN;c++) for(int d=0;d<N;d++){ for(int l=0;l<H;l++) env[l]=max(Uh[l+S*c],Uh[l]-128LL*S*d);
      for(int i=0;i<XN;i++) for(int j=0;j<N;j++){ if((abs(c-i)+1)*(abs(c-i)+1)+(j+1)*(j+1)>N*N) continue;
        double f=fresh(i,j,env.data()); candO[c*N+d].push_back(i*N+j); frO[c*N+d].push_back(f);
        if(c<N && c*c+d*d<N*N && i*i+(d+j)*(d+j)>=N*N){ cand2[c*N+d].push_back(i*N+j); fr2[c*N+d].push_back(f);} } } }
  vector<vector<int>> ol2(N*N), ol3(XN*N); vector<short> rk2((size_t)XN*N*XN*R2N,INF), rk3((size_t)XN*N*XN*R2N,INF);
  for(int m=2;m<=3;m++) for(int c=0;c<XN;c++) for(int d=0;d<N;d++){
    if(m==2 && !(c<N && c*c+d*d<N*N)) continue;
    auto &C=(m==2)?cand2[c*N+d]:candO[c*N+d]; auto &F=(m==2)?fr2[c*N+d]:frO[c*N+d];
    int n=C.size(); vector<double> g(n); vector<int> o(n); for(int k=0;k<n;k++){ g[k]=exp(-t0*F[k]/M); o[k]=k; }
    sort(o.begin(),o.end(),[&](int x,int y){ if(g[x]!=g[y]) return g[x]<g[y]; return C[x]<C[y];});
    auto &L=(m==2)?ol2[c*N+d]:ol3[c*N+d]; short*R=&((m==2)?rk2:rk3)[(size_t)(c*N+d)*XN*R2N];
    for(int k=0;k<n;k++){ L.push_back(C[o[k]]); int i=C[o[k]]/N,j=C[o[k]]%N; R[i*R2N+j]=k; } }
  size_t nmax=0; for(auto&L:ol3) nmax=max(nmax,L.size());
  vector<double> ek(nmax+2), ef(2*(size_t)M+2); for(size_t k=0;k<ek.size();k++) ek[k]=exp(-t0*k*dl); for(size_t f=0;f<ef.size();f++) ef[f]=exp(-t0*f/M);
  vector<double> Vn(NS,1.0), Vc(NS,1.0); long long chk=0;
  for(int m=MOVES;m>=3;m--){
    fill(Vc.begin(),Vc.end(),1.0); long long pairs=0; const vector<short>&RK=(m-1==2)?rk2:rk3;
    #pragma omp parallel for schedule(dynamic) reduction(+:pairs,chk)
    for(int cd=0;cd<XN*N;cd++){ int c=cd/N,d=cd%N; vector<long long> env(H), F((size_t)N*N);
      for(int ab=0;ab<XN*N;ab++){ int a=ab/N,b=ab%N; if(m==3 && !(a<N && a*a+b*b<N*N)) continue;
        const short*Rp=&RK[(size_t)ab*XN*R2N]; short rc=Rp[c*R2N+d]; if(rc==INF) continue;
        int E=min(b+d,N); for(int l=0;l<H;l++) env[l]=max(max(Uh[l+S*c],Uh[l+S*a]-128LL*S*d),Uh[l]-128LL*S*E);
        ftab(env.data(),F.data());
        if((ab*31+cd)%4099==0){ for(int i=0;i<N;i++) for(int j=0;j<N;j++) if((double)F[i*N+j]!=fresh(i,j,env.data())){fprintf(stderr,"FTAB MISMATCH\n"); exit(3);} chk++; }
        double acc=0; int k=0;
        for(int cell: ol3[c*N+d]){ int i=cell/N,j=cell%N;
          if(b+d+j<N) continue; short r1=Rp[i*R2N+d+j], r2=Rp[i*R2N+d+j+1]; if(r1<=rc || r2<=rc) continue;
          long long f=(i<N)?F[i*N+j]:0; acc+=ek[k]*ef[f]*Vn[sid(c,d,i,j)]; k++; }
        pairs+=k; Vc[sid(a,b,c,d)]=ek[k]+(1-exp(-t0*dl))*acc; } }
    swap(Vn,Vc); fprintf(stderr,"move %d pairs %lld checks %lld\n",m,pairs,chk);
  }
  vector<double> V2((size_t)N*N,1.0);
  for(int c=0;c<N;c++) for(int d=0;d<N;d++){ if(c*c+d*d>=N*N) continue; vector<long long> env(H);
    for(int l=0;l<H;l++) env[l]=max(Uh[l+S*c],Uh[l]-128LL*S*d); double acc=0; int k=0;
    for(int cell: ol2[c*N+d]){ int i=cell/N,j=cell%N; double z=k*dl+fresh(i,j,env.data())/M; acc+=exp(-t0*z)*Vn[sid(c,d,i,j)]; k++; }
    V2[c*N+d]=exp(-t0*k*dl)+(1-exp(-t0*dl))*acc; }
  vector<int> fi,fj; vector<double> ff;
  for(int i=0;i<H;i++) for(int j=0;j<H;j++) if((i+1)*(i+1)+(j+1)*(j+1)<=H*H){ long long tot=0;
    for(int l=0;l<H;l++){ long long B=Lh[l+1+(i+1)]; if(!B)break; long long v=128LL*j+B-Uh[l]; if(v>0) tot+=min(2*B,v);} fi.push_back(i);fj.push_back(j);ff.push_back(floor(tot/128.0)); }
  int mm=fi.size(); vector<double> gg(mm); vector<int> od(mm);
  for(int k=0;k<mm;k++){ gg[k]=exp(-t0*ff[k]/M)*V2[(size_t)(fi[k]/S)*N+fj[k]/S]; od[k]=k;}
  sort(od.begin(),od.end(),[&](int x,int y){ if(gg[x]!=gg[y]) return gg[x]<gg[y]; return make_pair(fi[x],fj[x])<make_pair(fi[y],fj[y]);});
  double acc=0,d1=1/M; for(int k=0;k<mm;k++){int o=od[k]; acc+=exp(-t0*(k*d1+ff[o]/M))*V2[(size_t)(fi[o]/S)*N+fj[o]/S];}
  double W=exp(-t0*mm*d1)+(1-exp(-t0*d1))*acc; printf("N %d S %d XN %d MOVES %d t0 %g: float W(t0) = %.9f  nmax %zu\n",N,S,XN,MOVES,t0,W,nmax);
  FILE*D=fopen(argv[6],"w"); fprintf(D,"SEARCH v1 N %d S %d XN %d MOVES %d\n",N,S,XN,MOVES);
  fprintf(D,"F1 %d",mm); for(int k=0;k<mm;k++) fprintf(D," %d",fi[od[k]]*H+fj[od[k]]); fprintf(D,"\n");
  for(int c=0;c<N;c++) for(int d=0;d<N;d++){ if(c*c+d*d>=N*N) continue; auto&L=ol2[c*N+d]; fprintf(D,"L 2 2 %d %d %zu",c,d,L.size()); for(int x:L) fprintf(D," %d",x); fprintf(D,"\n");}
  for(int c=0;c<XN;c++) for(int d=0;d<N;d++){ auto&L=ol3[c*N+d]; fprintf(D,"L 3 %d %d %d %zu",MOVES,c,d,L.size()); for(int x:L) fprintf(D," %d",x); fprintf(D,"\n");}
  fclose(D); return 0;
}
