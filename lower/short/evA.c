/* Program A, part 2: rigorous upper bounds UB(t_k) on the one-sided no-bypass probability, t_k = (k/K)^2,
   in double arithmetic with outward rounding by nextafter steps (updn.h), round-to-nearest throughout.  Reads the table file from tabA.
   eP = exp(-t/N^2) is enclosed by its Taylor polynomials: 1-x+x^2/2-x^3/6 <= e^{-x} <= 1-x+x^2/2 (0 <= x <= 1).
   Every other exponential is a power eP^n, tabulated by repeated multiplication (rounded down for the lower
   table, up for the upper table).  Output: k and UB as an exact hexadecimal double.
   usage: evA table.bin K kmax */
#include <stdio.h>
#include <stdlib.h>
#include "updn.h"
static void rd(void*p,size_t s,size_t n,FILE*f){ if(fread(p,s,n,f)!=n){fprintf(stderr,"read error\n");exit(1);} }
int main(int argc,char**argv){
  FILE *in=fopen(argv[1],"rb"); int K=atoi(argv[2]), kmax=atoi(argv[3]);
  int h[8]; rd(h,4,8,in); int N=h[0],mq=h[2],mz=h[3],NP=h[5],NC=h[6];
  int *f=malloc(4*(size_t)NP),*par=malloc(4*(size_t)NP); for(int r=0;r<NP;r++){ rd(&f[r],4,1,in); rd(&par[r],4,1,in); }
  int *nl=malloc(4*NC); int **lv=malloc(8*NC),**ct=malloc(8*NC); long long nmax=NP;
  long long zq=(long long)(N/mz)*(N/mz), qq=(long long)(N/mq)*(N/mq);
  for(int c=0;c<NC;c++){ rd(&nl[c],4,1,in); lv[c]=malloc(4*(nl[c]+1)); ct[c]=malloc(4*(nl[c]+1)); rd(lv[c],4,nl[c],in); rd(ct[c],4,nl[c],in);
    long long s=0; for(int g=0;g<nl[c];g++){ s+=ct[c][g]; if(qq*lv[c][g]>nmax) nmax=qq*lv[c][g]; } if(zq*s>nmax) nmax=zq*s; }
  for(int r=0;r<NP;r++) if(f[r]>nmax) nmax=f[r];
  nmax+=2; fprintf(stderr,"N %d mq %d mz %d NP %d NC %d nmax %lld\n",N,mq,mz,NP,NC,nmax);
  FILE *elog=getenv("EVA_ELOG")?fopen(getenv("EVA_ELOG"),"w"):NULL;
  #pragma omp parallel
  { double *lo=malloc(8*(size_t)nmax),*hi=malloc(8*(size_t)nmax); double *Phi=malloc(8*(size_t)NC);
    #pragma omp for schedule(dynamic,1)
    for(int k=0;k<=kmax;k++){
      /* x = k^2 / (K^2 N^2): enclose, then enclose e^{-x}.  Outward rounding by up/dn (updn.h), no fesetround. */
      double kq=(double)k*k, Kq=(double)K*K, Nq=(double)N*N;          /* exact integers */
      double xl=dn(dn(kq/Kq)/Nq), xh=up(up(kq/Kq)/Nq); if(xl<0) xl=0;
      double el=dn( dn( dn(1.0-xh) + dn(dn(xl*xl)*0.5) ) - up(up(up(xh*xh)*xh)/6.0) );   /* <= 1-x+x^2/2-x^3/6 */
      double eh=up( up(1.0-xl) + up(up(xh*xh)*0.5) ); if(eh>1.0) eh=1.0;                   /* >= 1-x+x^2/2 */
      if(elog){
        #pragma omp critical
        { fprintf(elog,"%d %a %a\n",k,el,eh); fflush(elog); } }
      lo[0]=1.0; for(long long n=1;n<nmax;n++) lo[n]=dn(lo[n-1]*el);
      hi[0]=1.0; for(long long n=1;n<nmax;n++) hi[n]=up(hi[n-1]*eh);
      /* Phi_C upper bound */
      for(int c=0;c<NC;c++){ double acc=0.0; long long before=0;
        for(int g=0;g<nl[c];g++){ double one_minus = up(1.0 - lo[zq*ct[c][g]]);   /* 1 - eZ^{count}, upper */
          acc = up(acc + up(up(hi[zq*before]*one_minus)*hi[qq*lv[c][g]])); before+=ct[c][g]; }
        acc = up(acc + hi[zq*before]); if(acc>1.0) acc=1.0; Phi[c]=acc; }
      double om = up(1.0 - lo[1]);   /* 1 - eP, upper */
      double ub=0.0; for(int r=0;r<NP;r++) ub = up(ub + up(up(up(hi[r]*om)*hi[f[r]])*Phi[par[r]]));
      ub = up(ub + hi[NP]); if(ub>1.0) ub=1.0;
      #pragma omp critical
      { printf("%d %a %.12f\n",k,ub,1.0-ub); fflush(stdout); }
    }
  }
}
