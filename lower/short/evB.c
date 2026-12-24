/* Program B, part 2: the same bound evaluated in ball arithmetic (FLINT/arb), followed by the short-range integral
     I = pi * sum_k UB(t_k)^2 * int_{s_k}^{s_{k+1}} (R - s) s exp(-lambda s^2) ds,   s_k = k/K, R = 113/100,
   with lambda = 2pi/3 - sqrt(3)/2 and the antiderivative in closed form (erf).  Reads the table file from tabB.
   usage: evB table.bin K */
#include <stdio.h>
#include <stdlib.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#define PREC 64
static void rd(void*p,size_t s,size_t n,FILE*f){ if(fread(p,s,n,f)!=n){fprintf(stderr,"read error\n");exit(1);} }
/* F(x) = int_0^x (R-u) u e^{-lam u^2} du = R(1-e^{-lam x^2})/(2lam) + x e^{-lam x^2}/(2lam) - sqrt(pi) erf(sqrt(lam) x)/(4 lam^{3/2}) */
static void Fprim(arb_t out,const arb_t x,const arb_t R,const arb_t lam){
  arb_t e,a,b,sl,pi; arb_init(e);arb_init(a);arb_init(b);arb_init(sl);arb_init(pi);
  arb_mul(a,x,x,PREC); arb_mul(a,a,lam,PREC); arb_neg(a,a); arb_exp(e,a,PREC);          /* e = exp(-lam x^2) */
  arb_one(a); arb_sub(a,a,e,PREC); arb_mul(a,a,R,PREC); arb_div(a,a,lam,PREC); arb_mul_2exp_si(a,a,-1);   /* R(1-e)/(2lam) */
  arb_mul(b,x,e,PREC); arb_div(b,b,lam,PREC); arb_mul_2exp_si(b,b,-1); arb_add(a,a,b,PREC);
  arb_sqrt(sl,lam,PREC); arb_mul(b,sl,x,PREC); arb_hypgeom_erf(b,b,PREC); arb_const_pi(pi,PREC); arb_sqrt(pi,pi,PREC);
  arb_mul(b,b,pi,PREC); arb_div(b,b,sl,PREC); arb_div(b,b,lam,PREC); arb_mul_2exp_si(b,b,-2); arb_sub(out,a,b,PREC);
  arb_clear(e);arb_clear(a);arb_clear(b);arb_clear(sl);arb_clear(pi); }
int main(int argc,char**argv){
  FILE *in=fopen(argv[1],"rb"); int K=atoi(argv[2]);
  int h[8]; rd(h,4,8,in); int N=h[0],mq=h[2],mz=h[3],NP=h[5],NC=h[6];
  int *f=malloc(4*(size_t)NP),*par=malloc(4*(size_t)NP); for(int r=0;r<NP;r++){ rd(&f[r],4,1,in); rd(&par[r],4,1,in); }
  int *nl=malloc(4*NC); int **lv=malloc(8*NC),**ct=malloc(8*NC); long long nmax=NP+1;
  long long zq=(long long)(N/mz)*(N/mz), qq=(long long)(N/mq)*(N/mq);
  for(int c=0;c<NC;c++){ rd(&nl[c],4,1,in); lv[c]=malloc(4*(nl[c]+1)); ct[c]=malloc(4*(nl[c]+1)); rd(lv[c],4,nl[c],in); rd(ct[c],4,nl[c],in);
    long long s=0; for(int g=0;g<nl[c];g++){ s+=ct[c][g]; if(qq*lv[c][g]>nmax) nmax=qq*lv[c][g]; } if(zq*s>nmax) nmax=zq*s; }
  for(int r=0;r<NP;r++) if(f[r]>nmax) nmax=f[r];
  nmax+=2;
  arb_t R,lam,pi,s3; arb_init(R);arb_init(lam);arb_init(pi);arb_init(s3);
  arb_set_ui(R,113); arb_div_ui(R,R,100,PREC);
  arb_const_pi(pi,PREC); arb_mul_ui(lam,pi,2,PREC); arb_div_ui(lam,lam,3,PREC); arb_sqrt_ui(s3,3,PREC); arb_mul_2exp_si(s3,s3,-1); arb_sub(lam,lam,s3,PREC);
  int kmax=0; while((double)(kmax+1)/K < 1.13-1e-12) kmax++;   /* s_k < R for k <= kmax; the last piece ends at R */
  arb_t *UB=malloc(sizeof(arb_t)*(kmax+1)); for(int k=0;k<=kmax;k++) arb_init(UB[k]);
  #pragma omp parallel
  { arb_ptr pw=_arb_vec_init(nmax); arb_ptr Phi=_arb_vec_init(NC); arb_t e,acc,tm,one; arb_init(e);arb_init(acc);arb_init(tm);arb_init(one); arb_one(one);
    #pragma omp for schedule(dynamic,1)
    for(int k=0;k<=kmax;k++){
      arb_set_ui(e,(ulong)k*k); arb_div_ui(e,e,(ulong)K*K,PREC); arb_div_ui(e,e,(ulong)N*N,PREC); arb_neg(e,e); arb_exp(e,e,PREC);
      arb_one(pw+0); for(long long n=1;n<nmax;n++) arb_mul(pw+n,pw+n-1,e,PREC);
      for(int c=0;c<NC;c++){ arb_zero(acc); long long before=0;
        for(int g=0;g<nl[c];g++){ arb_sub(tm,one,pw+zq*ct[c][g],PREC); arb_mul(tm,tm,pw+zq*before,PREC); arb_mul(tm,tm,pw+qq*lv[c][g],PREC); arb_add(acc,acc,tm,PREC); before+=ct[c][g]; }
        arb_add(Phi+c,acc,pw+zq*before,PREC); }
      arb_zero(acc); arb_t om; arb_init(om); arb_sub(om,one,pw+1,PREC);
      for(int r=0;r<NP;r++){ arb_mul(tm,pw+r,pw+f[r],PREC); arb_mul(tm,tm,Phi+par[r],PREC); arb_add(acc,acc,tm,PREC); }
      arb_mul(acc,acc,om,PREC); arb_add(acc,acc,pw+NP,PREC); arb_set(UB[k],acc); arb_clear(om);
      #pragma omp critical
      { printf("k %d  1-UB in ",k); arb_t b; arb_init(b); arb_sub(b,one,acc,PREC); arb_printd(b,12); printf("\n"); fflush(stdout); arb_clear(b); }
    }
    _arb_vec_clear(pw,nmax); _arb_vec_clear(Phi,NC); arb_clear(e);arb_clear(acc);arb_clear(tm);arb_clear(one);
  }
  arb_t I,a,b,x,W,u; arb_init(I);arb_init(a);arb_init(b);arb_init(x);arb_init(W);arb_init(u); arb_zero(I);
  for(int k=0;k<=kmax;k++){ arb_set_ui(x,k); arb_div_ui(x,x,K,PREC); Fprim(a,x,R,lam);
    if(k<kmax){ arb_set_ui(x,k+1); arb_div_ui(x,x,K,PREC); } else arb_set(x,R);
    Fprim(b,x,R,lam); arb_sub(W,b,a,PREC); arb_mul(u,UB[k],UB[k],PREC); arb_mul(u,u,W,PREC); arb_add(I,I,u,PREC); }
  arb_mul(I,I,pi,PREC);
  printf("I in "); arb_printd(I,15); printf("\n");
  /* Eriksson's certified tail lower bounds (sum of his four columns, 1e-10 units): 23092160+9707574+4547545+569592 */
  arb_t c; arb_init(c); arb_set_ui(c,23092160+9707574+4547545+569592); arb_div_ui(c,c,10000000000UL,PREC); arb_add(c,c,R,PREC); arb_sub(c,c,I,PREC);
  printf("c >= R - I + tails(Eriksson) in "); arb_printd(c,15); printf("\n");
  arf_t lb; arf_init(lb); arb_get_lbound_arf(lb,c,PREC); printf("certified lower end: %.12f\n",arf_get_d(lb,ARF_RND_DOWN));
}
