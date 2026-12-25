/* Program B, part 2 (5-edge): UB(t_k) in arb ball arithmetic and the integral I (closed form with erf).
   Reads tab5B's file.  usage: evB5 table.bin K S
   Psi_{C2,W}(t) is nonincreasing in t: for t_k we use Psi(t_{S floor(k/S)}), stored as a double rounded up. */
#include <stdio.h>
#include <stdlib.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#define PREC 64
typedef long long ll;
static void rd(void*p,size_t s,size_t n,FILE*f){ if(fread(p,s,n,f)!=n){fprintf(stderr,"read error\n");exit(1);} }
static void Fprim(arb_t out,const arb_t x,const arb_t R,const arb_t lam,slong prec){
  arb_t e,a,b,sl,pi; arb_init(e);arb_init(a);arb_init(b);arb_init(sl);arb_init(pi);
  arb_mul(a,x,x,prec); arb_mul(a,a,lam,prec); arb_neg(a,a); arb_exp(e,a,prec);
  arb_one(a); arb_sub(a,a,e,prec); arb_mul(a,a,R,prec); arb_div(a,a,lam,prec); arb_mul_2exp_si(a,a,-1);
  arb_mul(b,x,e,prec); arb_div(b,b,lam,prec); arb_mul_2exp_si(b,b,-1); arb_add(a,a,b,prec);
  arb_sqrt(sl,lam,prec); arb_mul(b,sl,x,prec); arb_hypgeom_erf(b,b,prec); arb_const_pi(pi,prec); arb_sqrt(pi,pi,prec);
  arb_mul(b,b,pi,prec); arb_div(b,b,sl,prec); arb_div(b,b,lam,prec); arb_mul_2exp_si(b,b,-2); arb_sub(out,a,b,prec);
  arb_clear(e);arb_clear(a);arb_clear(b);arb_clear(sl);arb_clear(pi); }
int main(int argc,char**argv){
  FILE *in=fopen(argv[1],"rb"); int K=atoi(argv[2]), S=atoi(argv[3]);
  int h[12]; rd(h,4,12,in); ll NPr; rd(&NPr,8,1,in);
  int N=h[0],mq=h[2],mz=h[3],mu=h[7],mq2=h[8],NP=h[10],NC=h[11];
  ll zq=(ll)(N/mz)*(N/mz), qq=(ll)(N/mq)*(N/mq), uq=(ll)(N/mu)*(N/mu), q2=(ll)(N/mq2)*(N/mq2);
  int *f=malloc(4*(size_t)NP),*par=malloc(4*(size_t)NP); for(int r=0;r<NP;r++){ rd(&f[r],4,1,in); rd(&par[r],4,1,in); }
  int *ng=malloc(4*NC); int **G=malloc(8*NC); ll nmax=NP+2;
  for(int c=0;c<NC;c++){ rd(&ng[c],4,1,in); G[c]=malloc(12*(size_t)(ng[c]+1)); rd(G[c],4,3*(size_t)ng[c],in);
    ll s=0,km=0; for(int g=0;g<ng[c];g++){ s+=G[c][3*g+1]; if(G[c][3*g]>km) km=G[c][3*g]; } if(zq*s+qq*km>nmax) nmax=zq*s+qq*km; }
  int *n2=malloc(4*NPr); int **L2=malloc(8*NPr),**C2=malloc(8*NPr);
  for(ll p=0;p<NPr;p++){ rd(&n2[p],4,1,in); L2[p]=malloc(4*(size_t)(n2[p]+1)); C2[p]=malloc(4*(size_t)(n2[p]+1)); rd(L2[p],4,n2[p],in); rd(C2[p],4,n2[p],in);
    ll s=0; for(int g=0;g<n2[p];g++){ s+=C2[p][g]; if(q2*L2[p][g]>nmax) nmax=q2*L2[p][g]; } if(uq*s>nmax) nmax=uq*s; }
  for(int r=0;r<NP;r++) if(f[r]>nmax) nmax=f[r];
  nmax+=2;
  arb_t R,lam,pi,s3; arb_init(R);arb_init(lam);arb_init(pi);arb_init(s3);
  arb_set_ui(R,113); arb_div_ui(R,R,100,128); arb_const_pi(pi,128); arb_mul_ui(lam,pi,2,128); arb_div_ui(lam,lam,3,128); arb_sqrt_ui(s3,3,128); arb_mul_2exp_si(s3,s3,-1); arb_sub(lam,lam,s3,128);
  int kmax=0; while((double)(kmax+1)/K < 1.13-1e-12) kmax++;
  arb_t *UB=malloc(sizeof(arb_t)*(kmax+1)); for(int k=0;k<=kmax;k++) arb_init(UB[k]);
  int NJ=kmax/S+1; double *PsiT=malloc(8*(size_t)NPr*NJ);
  /* phase 1: Psi at t_{S j}, parallel over pairs, one power table per thread and j */
  #pragma omp parallel
  { arb_ptr pw=_arb_vec_init(nmax); arb_t e,acc,tm,one; arb_init(e);arb_init(acc);arb_init(tm);arb_init(one); arb_one(one); arf_t ub; arf_init(ub);
    for(int j=0;j<NJ;j++){
      ulong k=(ulong)S*j; arb_set_ui(e,k*k); arb_div_ui(e,e,(ulong)K*K,PREC); arb_div_ui(e,e,(ulong)N*N,PREC); arb_neg(e,e); arb_exp(e,e,PREC);
      arb_one(pw+0); for(ll n=1;n<nmax;n++) arb_mul(pw+n,pw+n-1,e,PREC);
      #pragma omp for schedule(dynamic,256)
      for(ll p=0;p<NPr;p++){ arb_zero(acc); ll before=0;
        for(int g=0;g<n2[p];g++){ arb_sub(tm,one,pw+uq*C2[p][g],PREC); arb_mul(tm,tm,pw+uq*before,PREC); arb_mul(tm,tm,pw+q2*L2[p][g],PREC); arb_add(acc,acc,tm,PREC); before+=C2[p][g]; }
        arb_add(acc,acc,pw+uq*before,PREC); arb_get_ubound_arf(ub,acc,PREC); double d=arf_get_d(ub,ARF_RND_UP); if(d>1.0) d=1.0; PsiT[(size_t)p*NJ+j]=d; }
      #pragma omp master
      { fprintf(stderr,"Psi j=%d\n",j); }
    }
    _arb_vec_clear(pw,nmax); }
  /* phase 2: UB(t_k), parallel over k */
  #pragma omp parallel
  { arb_ptr pw=_arb_vec_init(nmax); arb_ptr Phi=_arb_vec_init(NC); arb_t e,acc,tm,one,om,ps; arb_init(e);arb_init(acc);arb_init(tm);arb_init(one);arb_init(om);arb_init(ps); arb_one(one); arf_t psf; arf_init(psf);
    #pragma omp for schedule(dynamic,1)
    for(int k=0;k<=kmax;k++){ int j=k/S;
      arb_set_ui(e,(ulong)k*k); arb_div_ui(e,e,(ulong)K*K,PREC); arb_div_ui(e,e,(ulong)N*N,PREC); arb_neg(e,e); arb_exp(e,e,PREC);
      arb_one(pw+0); for(ll n=1;n<nmax;n++) arb_mul(pw+n,pw+n-1,e,PREC);
      /* e^{-x m}(1 - e^{-x n}) e^{-x kap} = e^{-x(m+kap)} - e^{-x(m+n+kap)}, both enclosed by tabulated powers */
      for(int c=0;c<NC;c++){ arb_zero(acc); ll before=0; int *g3=G[c];
        for(int g=0;g<ng[c];g++){ ll i1=zq*before+qq*g3[3*g], i2=i1+zq*g3[3*g+1]; arb_sub(tm,pw+i1,pw+i2,PREC);
          arf_set_d(psf,PsiT[(size_t)g3[3*g+2]*NJ+j]); arb_addmul_arf(acc,tm,psf,PREC); before+=g3[3*g+1]; }
        arb_add(Phi+c,acc,pw+zq*before,PREC); }
      arb_zero(acc); arb_sub(om,one,pw+1,PREC);
      for(int r=0;r<NP;r++){ arb_mul(tm,pw+r,pw+f[r],PREC); arb_mul(tm,tm,Phi+par[r],PREC); arb_add(acc,acc,tm,PREC); }
      arb_mul(acc,acc,om,PREC); arb_add(acc,acc,pw+NP,PREC); arb_set(UB[k],acc);
      #pragma omp critical
      { printf("k %d  1-UB in ",k); arb_t b; arb_init(b); arb_sub(b,one,acc,PREC); arb_printd(b,12); printf("\n"); fflush(stdout); arb_clear(b); }
    }
  }
  arb_t I,a,b,x,W,u; arb_init(I);arb_init(a);arb_init(b);arb_init(x);arb_init(W);arb_init(u); arb_zero(I);
  for(int k=0;k<=kmax;k++){ arb_set_ui(x,k); arb_div_ui(x,x,K,128); Fprim(a,x,R,lam,128); if(k<kmax){ arb_set_ui(x,k+1); arb_div_ui(x,x,K,128); } else arb_set(x,R);
    Fprim(b,x,R,lam,128); arb_sub(W,b,a,128); arb_mul(u,UB[k],UB[k],128); arb_mul(u,u,W,128); arb_add(I,I,u,128); }
  arb_mul(I,I,pi,128); printf("I in "); arb_printd(I,15); printf("\n");
  arf_t ub; arf_init(ub); arb_get_ubound_arf(ub,I,128); printf("I upper end: %.15f\n",arf_get_d(ub,ARF_RND_UP));
}
