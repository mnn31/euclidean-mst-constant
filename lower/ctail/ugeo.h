/* Rigorous geometry on intervals: lens area and area of a union of discs (Green's theorem over uncovered arcs).
   Centres are exact doubles, radii are intervals. Any undecidable comparison sets ok=0 (caller then drops the cell). */
#include "iv.h"
typedef struct { double x,y; I r; } DiscI;
static inline I idist(double ax,double ay,double bx,double by){ return isqrt(iadd(isqr(isub(ip(bx),ip(ax))),isqr(isub(ip(by),ip(ay))))); }
/* area of the intersection of discs with radii r1, r2 at centre distance d (requires |r1-r2| < d < r1+r2) */
static I ilens(I r1,I r2,I d){
    I c1=idiv(iadd(isub(isqr(d),isqr(r2)),isqr(r1)), imul(iscale(d,2.0),r1));
    I c2=idiv(iadd(isub(isqr(d),isqr(r1)),isqr(r2)), imul(iscale(d,2.0),r2));
    if(c1.lo<-1) c1.lo=-1; if(c1.hi>1) c1.hi=1; if(c2.lo<-1) c2.lo=-1; if(c2.hi>1) c2.hi=1;
    I k=imul(imul(iadd(ineg(d),iadd(r1,r2)), iadd(d,isub(r1,r2))), imul(iadd(isub(d,r1),r2), iadd(d,iadd(r1,r2))));
    if(k.lo<0) k.lo=0;
    return isub(iadd(imul(isqr(r1),iacos(c1)), imul(isqr(r2),iacos(c2))), iscale(isqrt(k),0.5));
}
typedef struct { I th; I vx,vy; } APt;
static I union_area_iv(const DiscI* D,int n,int* ok){
    I total=ip(0.0); *ok=1; int keep[8];
    for(int i=0;i<n;i++){ keep[i]=1;
        for(int j=0;j<n;j++){ if(j==i) continue; I d=idist(D[i].x,D[i].y,D[j].x,D[j].y);
            I t=isub(iadd(d,D[i].r),D[j].r);          /* d + ri - rj <= 0  <=> disc i inside disc j */
            if(t.hi<0 || (t.hi<=0 && j<i)){ keep[i]=0; break; }   /* ties only for identical discs: keep the lower index */
            if(t.lo<=0 && !(d.lo==0 && d.hi==0 && D[i].r.lo==D[j].r.lo && D[i].r.hi==D[j].r.hi)){ *ok=0; return total; } } }
    for(int i=0;i<n;i++){ if(!keep[i]) continue;
        APt P[16]; int np=0;
        for(int j=0;j<n;j++){ if(j==i||!keep[j]) continue;
            I d=idist(D[i].x,D[i].y,D[j].x,D[j].y), rs=iadd(D[i].r,D[j].r), rd=isub(D[i].r,D[j].r);
            I ard = rd.lo>=0? rd : (rd.hi<=0? ineg(rd) : (I){0,fmax(-rd.lo,rd.hi)});
            if(d.lo>=rs.hi) continue;              /* disjoint (or tangent) */
            if(d.hi<=ard.lo) continue;             /* j inside i (i inside j was excluded above): no boundary crossing */
            if(!(d.hi<rs.lo && d.lo>ard.hi)){ *ok=0; return total; }
            I ex=idiv(isub(ip(D[j].x),ip(D[i].x)),d), ey=idiv(isub(ip(D[j].y),ip(D[i].y)),d);
            I a=idiv(iadd(isub(isqr(D[i].r),isqr(D[j].r)),isqr(d)), iscale(d,2.0));
            I h2=isub(isqr(D[i].r),isqr(a)); if(h2.hi<=0){ *ok=0; return total; } if(h2.lo<0) h2.lo=0; I h=isqrt(h2);
            for(int sg=-1;sg<=1;sg+=2){ I vx=isub(imul(a,ex), iscale(imul(h,ey),1.0)), vy=iadd(imul(a,ey), imul(h,ex));
                if(sg>0){ vx=iadd(imul(a,ex), imul(h,ey)); vy=isub(imul(a,ey), imul(h,ex)); }
                P[np].vx=vx; P[np].vy=vy; iv_fail=0; P[np].th=iatan2(vy,vx); if(iv_fail){ *ok=0; return total; } np++; } }
        if(np==0){ total=iadd(total, imul(IPI,isqr(D[i].r))); continue; }   /* whole circle is boundary of the union */
        for(int a1=1;a1<np;a1++){ APt t=P[a1]; int b=a1-1; double m=(t.th.lo+t.th.hi)/2;
            while(b>=0 && (P[b].th.lo+P[b].th.hi)/2>m){ P[b+1]=P[b]; b--; } P[b+1]=t; }
        for(int k=0;k+1<np;k++) if(!(P[k].th.hi<P[k+1].th.lo)){ *ok=0; return total; }
        for(int k=0;k<np;k++){ APt A=P[k], B=P[(k+1)%np];
            I dth=isub(B.th,A.th); if(k==np-1) dth=iadd(dth,iscale(IPI,2.0));
            /* arc midpoint: direction of (vA+vB), flipped if the arc exceeds pi */
            I wx=iadd(A.vx,B.vx), wy=iadd(A.vy,B.vy), wn=isqrt(iadd(isqr(wx),isqr(wy)));
            if(wn.lo<=1e-9){ *ok=0; return total; }
            int big; if(dth.lo>IPI.hi) big=1; else if(dth.hi<IPI.lo) big=0; else { *ok=0; return total; }
            I mx=imul(D[i].r,idiv(wx,wn)), my=imul(D[i].r,idiv(wy,wn)); if(big){ mx=ineg(mx); my=ineg(my); }
            mx=iadd(mx,ip(D[i].x)); my=iadd(my,ip(D[i].y));
            int covered=0;
            for(int j=0;j<n;j++){ if(j==i||!keep[j]) continue;
                I dd=isub(iadd(isqr(isub(mx,ip(D[j].x))),isqr(isub(my,ip(D[j].y)))), isqr(D[j].r));
                if(dd.hi<0){ covered=1; break; } if(dd.lo<=0){ *ok=0; return total; } }
            if(covered) continue;
            /* Green: (1/2) * integral (x dy - y dx) over the arc = r^2 dth/2 + (cx (yB-yA) - cy (xB-xA))/2 */
            I term=iscale(imul(isqr(D[i].r),dth),0.5);
            I lin=isub(iscale(isub(B.vy,A.vy),D[i].x>=0?D[i].x:0), iscale(isub(B.vx,A.vx),D[i].y>=0?D[i].y:0));
            if(D[i].x<0) lin=isub(lin, iscale(isub(B.vy,A.vy),-D[i].x));
            if(D[i].y<0) lin=iadd(lin, iscale(isub(B.vx,A.vx),-D[i].y));
            total=iadd(total, iadd(term, iscale(lin,0.5))); } }
    return total;
}
