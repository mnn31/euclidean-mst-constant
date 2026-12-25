/* Program A, part 2 (5-edge): rigorous UB(t_k), doubles with outward rounding by nextafter steps (../updn.h).  Reads tab5A's file.
   usage: evA5 table.bin K kmin kmax S   (prints k, UB as hex double, 1-UB)
   Psi_{C2,W}(t) is nonincreasing in t, so for t_k we use the upper bound Psi(t_{S floor(k/S)}) >= Psi(t_k). */
#include <stdio.h>
#include <stdlib.h>
#include "../updn.h"
typedef long long ll;
static void rd(void*p,size_t s,size_t n,FILE*f){ if(fread(p,s,n,f)!=n){fprintf(stderr,"read error\n");exit(1);} }
int main(int argc,char**argv){
  FILE *in=fopen(argv[1],"rb"); int K=atoi(argv[2]), kmin=atoi(argv[3]), kmax=atoi(argv[4]), S=atoi(argv[5]);
  int h[12]; rd(h,4,12,in); ll NPr; rd(&NPr,8,1,in);
  int N=h[0],mq=h[2],mz=h[3],mu=h[7],mq2=h[8],NP=h[10],NC=h[11];
  ll zq=(ll)(N/mz)*(N/mz), qq=(ll)(N/mq)*(N/mq), uq=(ll)(N/mu)*(N/mu), q2=(ll)(N/mq2)*(N/mq2);
  int *f=malloc(4*(size_t)NP),*par=malloc(4*(size_t)NP); for(int r=0;r<NP;r++){ rd(&f[r],4,1,in); rd(&par[r],4,1,in); }
  int *ng=malloc(4*NC); int **G=malloc(8*NC); ll nmax=NP+2;
  for(int c=0;c<NC;c++){ rd(&ng[c],4,1,in); G[c]=malloc(12*(size_t)(ng[c]+1)); rd(G[c],4,3*(size_t)ng[c],in);
    ll s=0; for(int g=0;g<ng[c];g++){ s+=G[c][3*g+1]; if(qq*G[c][3*g]>nmax) nmax=qq*G[c][3*g]; } if(zq*s>nmax) nmax=zq*s; }
  int *n2=malloc(4*NPr); int **L2=malloc(8*NPr),**C2=malloc(8*NPr);
  for(ll p=0;p<NPr;p++){ rd(&n2[p],4,1,in); L2[p]=malloc(4*(size_t)(n2[p]+1)); C2[p]=malloc(4*(size_t)(n2[p]+1)); rd(L2[p],4,n2[p],in); rd(C2[p],4,n2[p],in);
    ll s=0; for(int g=0;g<n2[p];g++){ s+=C2[p][g]; if(q2*L2[p][g]>nmax) nmax=q2*L2[p][g]; } if(uq*s>nmax) nmax=uq*s; }
  for(int r=0;r<NP;r++) if(f[r]>nmax) nmax=f[r];
  nmax+=2; fprintf(stderr,"NP %d NC %d pairs %lld nmax %lld\n",NP,NC,NPr,nmax);
  double *lo=malloc(8*(size_t)nmax),*hi=malloc(8*(size_t)nmax); double *Psi=malloc(8*(size_t)NPr), *Phi=malloc(8*(size_t)NC);
  int jlo=kmin/S, jhi=kmax/S; int NJ=jhi-jlo+1; double *PsiT=malloc(8*(size_t)NPr*NJ);
  /* Outward rounding by up/dn (../updn.h); no fesetround anywhere.  el and eh are also written to the file named by
     the environment variable EVA_ELOG (if set); ../chk_e.py checks el <= e^{-x} <= eh in exact rationals. */
  FILE *elog=getenv("EVA_ELOG")?fopen(getenv("EVA_ELOG"),"w"):NULL;
  #define POWERS(k) { int kk_=(k); double kq=(double)kk_*kk_, Kq=(double)K*K, Nq=(double)N*N; \
    double xl=dn(dn(kq/Kq)/Nq), xh=up(up(kq/Kq)/Nq); if(xl<0) xl=0; \
    double el=dn( dn( dn(1.0-xh) + dn(dn(xl*xl)*0.5) ) - up(up(up(xh*xh)*xh)/6.0) ); \
    double eh=up( up(1.0-xl) + up(up(xh*xh)*0.5) ); if(eh>1.0) eh=1.0; \
    if(elog){ fprintf(elog,"%d %a %a\n",kk_,el,eh); fflush(elog); } \
    lo[0]=1.0; for(ll n=1;n<nmax;n++) lo[n]=dn(lo[n-1]*el); \
    hi[0]=1.0; for(ll n=1;n<nmax;n++) hi[n]=up(hi[n-1]*eh); }
  for(int j=jlo;j<=jhi;j++){ POWERS(S*j);
    #pragma omp parallel
    {
      #pragma omp for schedule(dynamic,256)
      for(ll p=0;p<NPr;p++){ double acc=0.0; ll before=0;
        for(int g=0;g<n2[p];g++){ double om=up(1.0-lo[uq*C2[p][g]]); acc=up(acc+up(up(hi[uq*before]*om)*hi[q2*L2[p][g]])); before+=C2[p][g]; }
        acc=up(acc+hi[uq*before]); if(acc>1.0) acc=1.0; PsiT[(size_t)p*NJ+(j-jlo)]=acc; }
    }
    fprintf(stderr,"Psi j=%d done\n",j); }
  for(int k=kmin;k<=kmax;k++){ POWERS(k); int jj=k/S-jlo;
    for(ll p=0;p<NPr;p++) Psi[p]=PsiT[(size_t)p*NJ+jj];
    #pragma omp parallel
    {
      #pragma omp for schedule(dynamic,16)
      for(int c=0;c<NC;c++){ double acc=0.0; ll before=0; int *g3=G[c];
        for(int g=0;g<ng[c];g++){ double om=up(1.0-lo[zq*g3[3*g+1]]); acc=up(acc+up(up(up(hi[zq*before]*om)*hi[qq*g3[3*g]])*Psi[g3[3*g+2]])); before+=g3[3*g+1]; }
        acc=up(acc+hi[zq*before]); if(acc>1.0) acc=1.0; Phi[c]=acc; }
    }
    double om=up(1.0-lo[1]), ub=0.0; for(int r=0;r<NP;r++) ub=up(ub+up(up(up(hi[r]*om)*hi[f[r]])*Phi[par[r]])); ub=up(ub+hi[NP]); if(ub>1.0) ub=1.0;
    printf("%d %a %.12f\n",k,ub,1.0-ub); fflush(stdout); }
}
