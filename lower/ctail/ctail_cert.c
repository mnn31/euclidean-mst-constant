/* Rigorous lower bounds for Eriksson's C_3 and C_4 tail terms (109a lower bound), interval arithmetic with directed
   rounding (iv.h, ugeo.h copied unchanged from mnn31/random-steiner-tree-constant, commit daa0a4a).
   T_k = int_{113/100}^{12/5} C_k(r) dr,  C_k(r) = (1/k) P_Palm(|C(0)| = k) in the graph of edges < r.
   Scaling y = r w:  T_k = (1/(k (k-1)!)) int 1{conn_1(0,w)} G_{2k-2}(A(0,w)) dw,  A = area of the union of unit discs,
   G_m(A) = int_R^{12/5} rho^m e^{-A rho^2} d rho  (decreasing in A).
   Polar coordinates: w1 = r1 e1 (rotation: 2 pi), w2 = r2 (c, sqrt(1-c^2)), c = cos(alpha), alpha in (0,pi) (reflection: 2).
   A3(r1,r2,c) = |B(0) u B(w1) u B(w2)|.
   k = 3 (root at the middle of a path, or any vertex of a triangle):
     T3 = (1/6) 4 pi int r1 dr1 r2 dr2 dalpha (1 + 2 1{|w1-w2| > 1}) G4(A3).
   k = 4 (MST shapes; mass transport: star counted at its centre, path at an inner vertex, times 3! labellings):
     T4 = (4/24) * labelled star integral + (2*6/24) * path role integral, and A is bounded above by
       star 0 - {w1,w2,w3}:  A <= A3(r1,r2,c) + h(r3),  path w2 - 0 - w1 - w3 (b = w1):  A <= A3(r1,r2,c) + h(|w3 - w1|),
       h(d) = pi - lens(d) = |B(x) \ B(y)| for |xy| = d (increasing).
     MST = star at 0  iff every pair has angle > theta*(ri,rj) = acos(min/(2 max));
     MST = path a-0-b-c  iff  angle(a,b) > theta*(|a|,|b|),  angle at b between b->0 and b->c > theta*(|b|,|bc|),
                              |ac| > max(|a|,|b|,|bc|).
   All radii < 1 (edges < 1).  usage: ctail_cert NR NC NR3 [MODE: 1 = T3 only, 2 = T4 only, 3 = both]  */
#include "ugeo.h"
#ifdef _OPENMP
#include <omp.h>
#endif
static const double RL = 1.13, RH = 2.4;   /* RL is replaced by nextafter(1.13, +inf) >= 113/100 below */
#define NGT 20000
static double GL4[NGT+1], GL6[NGT+1], A0G, DAG = 1.0/2048;
/* exp(-y) for y >= 0 (point), enclosure: Taylor of exp(-y/2^k) + alternating remainder, then k squarings */
static I iexpm(double y){ int k=0; double z=y; while(z>1.0/1024){ z*=0.5; k++; }   /* exact halvings */
    I Z=ip(z), s=ip(1.0), term=ip(1.0);
    for(int n=1;n<=8;n++){ term=idiv(imul(term,Z),ip((double)n)); s=(n&1)?isub(s,term):iadd(s,term); }
    I rem=idiv(imul(term,Z),ip(9.0)); s.lo=s.lo-rem.hi; s.hi=up_add(s.hi,rem.hi);   /* |R| <= z^9/9! */
    for(int j=0;j<k;j++) s=isqr(s); return s; }
static void build_G(void){
    /* lower Riemann sums: rho^m e^{-A rho^2} is decreasing on [RL,RH] for A >= pi (max at sqrt(m/(2A)) < 1.13) */
    int n=8192; double rl=nextafter(RL,INFINITY);
    A0G=IPI.lo;   /* table points A_j = A0G + j*DAG (exact doubles as computed) */
    for(int j=0;j<=NGT;j++){ GL4[j]=0; GL6[j]=0; }
    #pragma omp parallel
    { iv_init(); double *p4=calloc(NGT+1,sizeof(double)), *p6=calloc(NGT+1,sizeof(double));
      #pragma omp for schedule(static)
      for(int i=0;i<n;i++){ double a=rl+(RH-rl)*i/n, b=(i==n-1)?RH:rl+(RH-rl)*(i+1)/n; if(b>RH) b=RH;
        double h=dn_add(b,-a); I B=ip(b), B2=isqr(B), B4=isqr(B2), B6=imul(B4,B2);
        I e0=iexpm(imul(ip(A0G),B2).hi);            /* e^{-A0 b^2} lower via upper exponent */
        I q=iexpm(imul(ip(DAG),B2).hi); I e=e0;
        for(int j=0;j<=NGT;j++){ /* e encloses something <= e^{-A_j b^2}: lower ends only are used */
            p4[j]=dn_add(p4[j], dn_mul(h, dn_mul(B4.lo, e.lo))); p6[j]=dn_add(p6[j], dn_mul(h, dn_mul(B6.lo, e.lo)));
            e.lo=dn_mul(e.lo,q.lo); } }
      #pragma omp critical
      { for(int j=0;j<=NGT;j++){ GL4[j]=dn_add(GL4[j],p4[j]); GL6[j]=dn_add(GL6[j],p6[j]); } }
      free(p4); free(p6); } }
/* note: A_j = A0G + j DAG is only used through monotonicity: e.lo after j steps is <= e^{-(A0G + j DAG) b^2} since each
   factor is a lower bound of the exact factor; and A0G + j*DAG (exact real) <= the double table key used below. */
static double Glo(const double *T,double A){   /* lower bound of G(A): smallest j with A0G + j DAG >= A */
    double x=up_div(up_add(A,-A0G),DAG); long j=(long)ceil(x); if(j<0) j=0; if(j>NGT) return 0; return T[j]; }
static double THH[1024][1024], THX[1024][1024];   /* theta* upper bounds: (r-cell, r-cell) and (r-cell, r3-cell) */
static int NR,NC,NR3,MODE=7;
int main(int argc,char**argv){
    NR=atoi(argv[1]); NC=atoi(argv[2]); NR3=atoi(argv[3]); if(argc>4) MODE=atoi(argv[4]); iv_init();   /* MODE: 1 = T3, 2 = T4, 3 = both */
    if(NR>1024||NR3>1024){ fprintf(stderr,"NR too big\n"); return 1; }
    build_G();
    for(int i=0;i<NR;i++) for(int j=0;j<NR;j++){ double mn=fmin(i,j)/(double)NR, mx=fmax(i+1,j+1)/(double)NR;
        double ratio=dn_div(mn,dn_mul(2.0,mx)); THH[i][j]=iacos(ip(ratio)).hi; }
    for(int i=0;i<NR;i++) for(int j=0;j<NR3;j++){ double mn=fmin((double)i/NR,(double)j/NR3), mx=fmax((double)(i+1)/NR,(double)(j+1)/NR3);
        double ratio=dn_div(mn,dn_mul(2.0,mx)); THX[i][j]=iacos(ip(ratio)).hi; }
    double T3=0, T4s=0, T4p=0;
    #pragma omp parallel reduction(+:T3,T4s,T4p)
    { iv_init(); double s3=0, s4s=0, s4p=0;
      #pragma omp for schedule(dynamic,1) collapse(2)
      for(int i1=0;i1<NR;i1++) for(int i2=0;i2<NR;i2++){
        double ra=(double)i1/NR, rb=(double)(i1+1)/NR, qa=(double)i2/NR, qb=(double)(i2+1)/NR;
        double m1=dn_mul(dn_add(dn_mul(rb,rb),-up_mul(ra,ra)),0.5), m2=dn_mul(dn_add(dn_mul(qb,qb),-up_mul(qa,qa)),0.5);
        double ratio12=dn_div(fmin(ra,qa),dn_mul(2.0,fmax(rb,qb)));   /* alpha > theta12 surely iff c1 <= ratio12 */
        double r1m=(ra+rb)/2, r2m=(qa+qb)/2;
        for(int ic=0;ic<NC;ic++){
          double c0=-1+2.0*ic/NC, c1=-1+2.0*(ic+1)/NC;
          I al0=iacos(ip(c1)), al1=iacos(ip(c0));    /* alpha in [al0, al1] */
          double dal=dn_add(al1.lo,-al0.hi); if(dal<=0) continue;
          /* A3 upper bound over the cell */
          double cm=(c0+c1)/2; double px=dn_mul(r2m,cm), py=dn_mul(r2m,sqrt(dn_add(1.0,-up_mul(cm,cm))));
          I Rq={qa,qb}, Cc={c0,c1}; I wx=imul(Rq,Cc), wy=imul(Rq,isqrt(isub(ip(1.0),isqr(Cc))));
          double ex=fmax(up_add(wx.hi,-px),up_add(px,-wx.lo)), ey=fmax(up_add(wy.hi,-py),up_add(py,-wy.lo));
          double d2=isqrt(iadd(isqr(ip(ex)),isqr(ip(ey)))).hi, d1=up_mul(0.5,dn_add(rb,-ra));
          DiscI D3[3]={{0,0,{1,1}},{r1m,0,{1,1}},{px,py,{1,1}}}; int ok; iv_fail=0; I U=union_area_iv(D3,3,&ok);
          double A3=(ok&&!iv_fail)?U.hi:up_mul(3.0,IPI.hi); iv_fail=0;
          A3=up_add(A3, up_mul(2.0,up_add(d1,d2)));
          /* T3 */
          I W1={ra,rb}; I dd=isub(iadd(isqr(W1),isqr(Rq)), iscale(imul(imul(W1,Rq),Cc),2.0));   /* |w1-w2|^2 */
          double wgt=(dd.lo>1.0)?3.0:1.0;
          if(MODE&1) s3=dn_add(s3, dn_mul(dn_mul(dn_mul(m1,m2),dal), dn_mul(wgt,Glo(GL4,A3))));
          /* T4 */
          if(!(MODE&2) || !(c1<=ratio12)) continue;
          /* path geometry: b = w1 (x-axis), a = w2; a - b and its direction */
          I abx=isub(wx,ip(0)), aby=wy; abx=isub(imul(Rq,Cc),W1);   /* a - b = (r2 c - r1, r2 s) */
          I Dab=isqrt(iadd(isqr(abx),isqr(aby))); iv_fail=0; I dir=iatan2(aby,abx); int dirok=!iv_fail; iv_fail=0;
          if(!dirok){ dir.lo=0; dir.hi=IPI.hi; }
          for(int i3=0;i3<NR3;i3++){ double sa=(double)i3/NR3, sb=(double)(i3+1)/NR3;
            double m3=dn_mul(dn_add(dn_mul(sb,sb),-up_mul(sa,sa)),0.5);
            I hh=isub(IPI, ilens(ip(1.0),ip(1.0),ip(sb))); double Ah=up_add(A3,hh.hi);   /* h increasing: h(sb) */
            double g=Glo(GL6,Ah); if(g<=0) continue;
            /* star: phi avoids (-th13, th13) and (al0 - th23, al1 + th23) */
            double th13=THX[i1][i3], th23=THX[i2][i3];
            double L1=up_mul(2.0,th13), p=dn_add(al0.lo,-th23), q=up_add(al1.hi,th23), L2=up_add(q,-p);
            double ov=0; if(p<th13) ov=dn_add(fmin(th13,q),-fmax(p,-th13)); if(ov<0) ov=0;       /* right overlap */
            double ov2=0; double twopi=iscale(IPI,2.0).lo; if(q>dn_add(twopi,-th13)) ov2=dn_add(q,-up_add(twopi,-th13)); if(ov2<0) ov2=0;
            double uni=up_add(up_add(L1,L2),-(ov+ov2)); double phim=dn_add(twopi,-uni); if(phim<0) phim=0;
            if(phim>0) s4s=dn_add(s4s, dn_mul(dn_mul(dn_mul(m1,m2),dn_mul(dal,m3)), dn_mul(phim,g)));
            /* path a(w2) - 0 - b(w1) - c, c = b + r3 e^{i gamma}: |gamma| < lam = pi - theta*(r1,r3); c outside B(a, M) */
            double lam=dn_add(IPI.lo,-THX[i1][i3]); if(lam<=0) continue;
            double Mx=fmax(fmax(rb,qb),sb);   /* M <= Mx; |ac| > M needed: forbid |c-a| <= Mx */
            I R3={sa,sb};
            double forb=0;   /* length of gamma in [-lam,lam] where |c - a| <= Mx is possible */
            if(Dab.lo>=up_add(Mx,sb)) forb=0;
            else { I cs=idiv(isub(iadd(isqr(R3),isqr(Dab)),ip(Mx*Mx)), imul(iscale(R3,2.0),Dab));
                   double cl=cs.lo; if(!(Dab.lo>0)) cl=-1; if(cl<-1) cl=-1;
                   double psi=(cl>=1)?0:iacos(ip(cl)).hi;   /* half-width upper bound */
                   double f0=dn_add(dir.lo,-psi), f1=up_add(dir.hi,psi);
                   if(up_add(f1,-f0)>=twopi) forb=up_mul(2.0,lam);
                   else for(int k=-1;k<=1;k++){ double g0=f0+k*iscale(IPI,2.0).lo, g1=f1+k*iscale(IPI,2.0).hi;
                        if(k<0){ g0=dn_add(f0,-iscale(IPI,2.0).hi); g1=up_add(f1,-iscale(IPI,2.0).lo); }
                        if(k>0){ g0=dn_add(f0,iscale(IPI,2.0).lo); g1=up_add(f1,iscale(IPI,2.0).hi); }
                        double lo=fmax(g0,-lam), hi=fmin(g1,lam); if(hi>lo) forb=up_add(forb,up_add(hi,-lo)); } }
            double gam=dn_add(dn_mul(2.0,lam),-forb); if(gam<=0) continue;
            s4p=dn_add(s4p, dn_mul(dn_mul(dn_mul(m1,m2),dn_mul(dal,m3)), dn_mul(gam,g))); } } }
      T3+=s3; T4s+=s4s; T4p+=s4p; }
    /* prefactors (sums were rounded down; reduction '+' in downward mode keeps lower bounds) */
    I K3=idiv(iscale(IPI,4.0),ip(6.0));          /* (1/6) * 2pi * 2 */
    I K4s=idiv(iscale(IPI,4.0),ip(6.0));         /* (4/24) * 2pi * 2 */
    I K4p=iscale(IPI,2.0);                       /* (12/24) * 2pi * 2 */
    double t3=dn_mul(K3.lo,T3), t4s=dn_mul(K4s.lo,T4s), t4p=dn_mul(K4p.lo,T4p);
    printf("NR=%d NC=%d NR3=%d MODE=%d  CERTIFIED  T3 >= %.10f   T4 >= %.10f (star %.10f + path %.10f)   T3+T4 >= %.10f\n",
           NR,NC,NR3,MODE,t3,dn_add(t4s,t4p),t4s,t4p,dn_add(t3,dn_add(t4s,t4p)));
    return 0; }
