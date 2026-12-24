/* Minimal interval arithmetic with directed rounding (IEEE 754 double).
   The FPU rounding mode must be FE_DOWNWARD (call iv_init() in every thread). Lower ends are computed directly
   (rounded down); upper ends as -( (-a) op b ) which, rounded down, is the upward-rounded result.
   sqrt is correctly rounded by IEEE; the upper end of sqrt is nextafter(sqrt_down(x), +inf).
   atan uses three argument halvings and an alternating Taylor series with an explicit remainder bound.
   Compile with: -O2 -frounding-math -ffp-contract=off -fno-fast-math */
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
typedef struct { double lo, hi; } I;
static inline void iv_init(void){ if(fesetround(FE_DOWNWARD)!=0){ fprintf(stderr,"fesetround failed\n"); exit(1);} }
static inline double dn_add(double a,double b){ return a+b; }
static inline double up_add(double a,double b){ return -((-a)-b); }
static inline double dn_mul(double a,double b){ return a*b; }
static inline double up_mul(double a,double b){ return -((-a)*b); }
static inline double dn_div(double a,double b){ return a/b; }
static inline double up_div(double a,double b){ return -((-a)/b); }
static inline I ip(double x){ I r={x,x}; return r; }
static inline I iadd(I a,I b){ I r={a.lo+b.lo, up_add(a.hi,b.hi)}; return r; }
static inline I isub(I a,I b){ I r={a.lo-b.hi, up_add(a.hi,-b.lo)}; return r; }
static inline I ineg(I a){ I r={-a.hi,-a.lo}; return r; }
static inline I imul(I a,I b){
    double p1=dn_mul(a.lo,b.lo),p2=dn_mul(a.lo,b.hi),p3=dn_mul(a.hi,b.lo),p4=dn_mul(a.hi,b.hi);
    double q1=up_mul(a.lo,b.lo),q2=up_mul(a.lo,b.hi),q3=up_mul(a.hi,b.lo),q4=up_mul(a.hi,b.hi);
    I r={fmin(fmin(p1,p2),fmin(p3,p4)), fmax(fmax(q1,q2),fmax(q3,q4))}; return r; }
static inline I isqr(I a){ if(a.lo>=0){ I r={dn_mul(a.lo,a.lo),up_mul(a.hi,a.hi)}; return r; }
    if(a.hi<=0){ I r={dn_mul(a.hi,a.hi),up_mul(a.lo,a.lo)}; return r; }
    I r={0, fmax(up_mul(a.lo,a.lo),up_mul(a.hi,a.hi))}; return r; }
static int iv_fail=0;   /* set when an operation is undefined on the interval (division by 0, sqrt of negative) */
#pragma omp threadprivate(iv_fail)
static inline I idiv(I a,I b){ if(b.lo<=0 && b.hi>=0){ iv_fail=1; I r={-INFINITY,INFINITY}; return r; }
    double p1=dn_div(a.lo,b.lo),p2=dn_div(a.lo,b.hi),p3=dn_div(a.hi,b.lo),p4=dn_div(a.hi,b.hi);
    double q1=up_div(a.lo,b.lo),q2=up_div(a.lo,b.hi),q3=up_div(a.hi,b.lo),q4=up_div(a.hi,b.hi);
    I r={fmin(fmin(p1,p2),fmin(p3,p4)), fmax(fmax(q1,q2),fmax(q3,q4))}; return r; }
static inline I isqrt(I a){ if(a.hi<0){ iv_fail=1; I r={0,0}; return r; }
    I r={ a.lo>0? sqrt(a.lo):0, nextafter(sqrt(a.hi),INFINITY)}; return r; }
static inline I iscale(I a,double c){ /* c exact double >= 0 */ I r={dn_mul(a.lo,c),up_mul(a.hi,c)}; return r; }
static inline I ihull(I a,I b){ I r={fmin(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static const I IPI={3.141592653589793, 3.1415926535897936};   /* pi lies strictly between these doubles */
/* atan of a single double p, enclosed */
static I iatan_pt(double p){
    if(p<0){ return ineg(iatan_pt(-p)); }
    I y=ip(p), one=ip(1.0);
    for(int k=0;k<3;k++){ y=idiv(y, iadd(one, isqrt(iadd(one,isqr(y))))); }   /* atan(p)=8 atan(y) */
    I y2=isqr(y), term=y, s=ip(0.0); int N=16;
    for(int k=0;k<=N;k++){ I t=iscale(term,1.0); t=idiv(t,ip(2.0*k+1)); s= (k&1)? isub(s,t) : iadd(s,t); term=imul(term,y2); }
    /* remainder of the alternating series with decreasing terms: |R| <= y^(2N+3)/(2N+3); term now holds y^(2N+3) */
    double R=up_div(term.hi,2.0*N+3); s.lo=s.lo-R; s.hi=up_add(s.hi,R);
    return iscale(s,8.0);
}
static inline I iatan(I x){ I a=iatan_pt(x.lo), b=iatan_pt(x.hi); I r={a.lo,b.hi}; return r; }
/* atan2 on intervals, result in (-pi, pi]; sets iv_fail on branch ambiguity */
static I iatan2(I y,I x){
    if(x.lo>0) return iatan(idiv(y,x));
    if(x.hi<0){ I t=iatan(idiv(y,x)); if(y.lo>=0) return iadd(t,IPI); if(y.hi<0) return isub(t,IPI); iv_fail=1; return t; }
    I half={1.5707963267948966-1e-15, 1.5707963267948966+1e-15};   /* encloses pi/2 */
    if(y.lo>0) return isub(half, iatan(idiv(x,y)));
    if(y.hi<0) return isub(ineg(half), iatan(idiv(x,y)));
    iv_fail=1; I r={-4,4}; return r;
}
/* acos of an interval inside [-1,1] (clamped), decreasing */
static I iacos_pt(double z){ if(z>1) z=1; if(z<-1) z=-1; I Z=ip(z); I s=isqrt(isub(ip(1.0),isqr(Z))); if(s.lo<0) s.lo=0; return iatan2(s,Z); }
static inline I iacos(I z){ I a=iacos_pt(z.hi), b=iacos_pt(z.lo); I r={a.lo,b.hi}; return r; }
