/* Program B, part 1: the same integer tables as program A, computed independently by row intervals
   (no bitsets, no per-cell tests for Q or for the bridge counts).  Units 1/N, N = 1280; A = (-N/2,0), B = (N/2,0).
   usage: tabB m mq mz delta out.bin  (writes the same binary layout as tabA, so the two files can be compared) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long i64;
#define NN 1280
static const i64 N2 = (i64)NN*NN;
static i64 rsqrt_floor(i64 v){ if(v<0) return -1; i64 r=(i64)floor(sqrt((double)v)); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r; }
static i64 rsqrt_ceil(i64 v){ if(v<=0) return 0; i64 r=rsqrt_floor(v); return r*r==v?r:r+1; }
static i64 fdiv(i64 a,i64 b){ i64 q=a/b; if((a%b!=0)&&((a<0)!=(b<0))) q--; return q; }   /* floor(a/b), b>0 */
static i64 cdiv(i64 a,i64 b){ return -fdiv(-a,b); }
static i64 imax(i64 a,i64 b){return a>b?a:b;} static i64 imin(i64 a,i64 b){return a<b?a:b;}
static int *F_, *I_, *J_;
static int byrank(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; if(F_[x]!=F_[y]) return F_[x]>F_[y]?-1:1; if(I_[x]!=I_[y]) return I_[x]<I_[y]?-1:1; return (J_[x]>J_[y])-(J_[x]<J_[y]); }
static int desc(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; return (x<y)-(x>y); }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  int m=atoi(argv[1]), mq=atoi(argv[2]), mz=atoi(argv[3]), delta=atoi(argv[4]);
  i64 cs=NN/m, qs=NN/mq, zs=NN/mz;
  /* --- fine P cells, column by column: x in [i,i+1], y in [j,j+1] ---
     (a) farthest point of the cell from B=(640,0) within distance N: dx = max(|i-640|,|i+1-640|), (j+1)^2 <= N2 - dx^2
     (b) nearest point from A=(-640,0) at distance >= N: (i+640)^2 + j^2 >= N2 */
  int jlo[1920], jhi[1920]; int NP=0;
  for(int i=0;i<1920;i++){ i64 dx=imax(llabs(i-640),llabs(i+1-640)); i64 top=rsqrt_floor(N2-dx*dx)-1; /* max j */
    i64 bot=rsqrt_ceil(N2-(i64)(i+640)*(i+640)); /* min j */ if(top>1279) top=1279;
    if(top<bot||N2-dx*dx<0){ jlo[i]=0; jhi[i]=0; } else { jlo[i]=(int)bot; jhi[i]=(int)top+1; NP+=jhi[i]-jlo[i]; } }
  int *Pi=malloc(4*NP),*Pj=malloc(4*NP),*f=malloc(4*NP); { int k=0; for(int i=0;i<1920;i++) for(int j=jlo[i];j<jhi[i];j++){Pi[k]=i;Pj[k]=j;k++;} }
  /* --- f: mirrored fine Q cells (a,l) = [-a-1,-a] x [l,l+1] with (a,l) a P cell; farthest distance <= N:
         (i+a+2)^2 + (|j-l|+1)^2 <= N2.  For each column a: |j-l| <= w(a) := floor(sqrt(N2-(i+a+2)^2)) - 1 */
  #pragma omp parallel for schedule(dynamic,2048)
  for(int k=0;k<NP;k++){ int i=Pi[k],j=Pj[k]; i64 tot=0;
    for(int a=0;a<1920;a++){ if(jhi[a]<=jlo[a]) continue; i64 r=N2-(i64)(i+a+2)*(i+a+2); if(r<1) break; i64 w=rsqrt_floor(r)-1; if(w<0) continue;
      i64 L=imax(jlo[a],j-w), H=imin(jhi[a]-1,j+w); if(H>=L) tot+=H-L+1; }
    f[k]=(int)tot; }
  i64 M2=0; for(int k=0;k<NP;k++) M2+=f[k];
  /* --- coarse parents --- */
  int CI=1920/cs+2, CJ=1280/cs+2; int *cidx=malloc(4*CI*CJ); for(int x=0;x<CI*CJ;x++) cidx[x]=-1;
  int *Cx=malloc(4*CI*CJ),*Cy=malloc(4*CI*CJ),NC=0; int *par=malloc(4*NP);
  for(int k=0;k<NP;k++){ int I=Pi[k]/cs, J=Pj[k]/cs; int key=I*CJ+J; if(cidx[key]<0){cidx[key]=NC;Cx[NC]=I;Cy[NC]=J;NC++;} par[k]=cidx[key]; }
  /* --- Q rows: cells [X qs,(X+1)qs] x [Y qs,(Y+1)qs]; farthest from A within N, nearest from B >= N.  Per row: X interval [QL,QR]. */
  i64 *QL=malloc(8*mq),*QR=malloc(8*mq); i64 NQ=0;
  for(i64 Y=0;Y<mq;Y++){ i64 y0=Y*qs,y1=y0+qs; QL[Y]=1; QR[Y]=0; int seen=0, gap=0;
    for(i64 X=-2*mq;X<mq;X++){ i64 x0=X*qs,x1=x0+qs;
      i64 fdx=imax(llabs(x0+640),llabs(x1+640)), fdy=y1; int in1 = fdx*fdx+fdy*fdy<=N2;
      i64 ndx = (640<x0)?x0-640:((640>x1)?640-x1:0), ndy=y0; int in2 = ndx*ndx+ndy*ndy>=N2;
      if(in1&&in2){ if(!seen){QL[Y]=X;seen=1;} else if(gap){fprintf(stderr,"Q row not an interval\n");return 1;} QR[Y]=X; } else if(seen) gap=1; }
    if(QR[Y]>=QL[Y]) NQ+=QR[Y]-QL[Y]+1; }
  /* --- Z cells: nearest distance from A and from B both >= N, y in [0,2], x in [-3,3] --- */
  i64 NZ=0; int *Zx=malloc(4*12*mz*mz),*Zy=malloc(4*12*mz*mz);
  for(i64 X=-3*mz;X<3*mz;X++) for(i64 Y=0;Y<2*mz;Y++){ i64 x0=X*zs,x1=x0+zs,y0=Y*zs; 
      i64 da=(-640<x0)?x0+640:((-640>x1)?-640-x1:0), db=(640<x0)?x0-640:((640>x1)?640-x1:0);
      if(da*da+y0*y0>=N2 && db*db+y0*y0>=N2){ Zx[NZ]=(int)x0; Zy[NZ]=(int)y0; NZ++; } }
  /* tables: Dmax[d] = floor(sqrt(N2-d^2)) (farthest-distance budget), Gmin[d] = ceil(sqrt(N2-d^2)) (nearest-distance need) */
  i64 *Dmax=malloc(8*(NN+1)),*Gmin=malloc(8*(NN+1)); for(i64 d=0;d<=NN;d++){ Dmax[d]=rsqrt_floor(N2-d*d); Gmin[d]=rsqrt_ceil(N2-d*d); }
  fprintf(stderr,"NP %d M2 %lld NC %d NQ %lld NZ %lld\n",NP,(long long)M2,NC,(long long)NQ,(long long)NZ);
  int **lev=malloc(8*NC),**cnt=malloc(8*NC); int *nl=malloc(4*NC);
  #pragma omp parallel for schedule(dynamic)
  for(int c=0;c<NC;c++){ i64 a0=(i64)Cx[c]*cs,a1=a0+cs,b0=(i64)Cy[c]*cs,b1=b0+cs;
    /* per Q row: allowed X outside (XA, XB): X <= XA or X >= XB (nearest distance from C >= N) */
    i64 *XA=malloc(8*mq),*XB=malloc(8*mq);
    for(i64 Y=0;Y<mq;Y++){ i64 y0=Y*qs,y1=y0+qs; i64 gy = (y0>b1)?y0-b1:((b0>y1)?b0-y1:0);
      if(gy>=NN){ XA[Y]=(i64)1<<40; XB[Y]=-((i64)1<<40); continue; }   /* every X allowed */
      i64 G=Gmin[gy]; XA[Y]=fdiv(a0-G,qs)-1; XB[Y]=cdiv(a1+G,qs); }
    int *L=malloc(4*NZ); int k=0;
    for(i64 w=0;w<NZ;w++){ i64 x0=Zx[w],x1=x0+zs,y0=Zy[w],y1=y0+zs;
      /* z cell farthest distance from C within N */
      i64 fx=imax(llabs(x1-a0),llabs(a1-x0)), fy=imax(llabs(y1-b0),llabs(b1-y0)); if(fx*fx+fy*fy>N2) continue;
      i64 tot=0;
      for(i64 Y=0;Y<mq;Y++){ if(QR[Y]<QL[Y]) continue; i64 qy0=Y*qs,qy1=qy0+qs; i64 dy=imax(llabs(qy1-y0),llabs(y1-qy0)); if(dy>NN) continue;
        i64 D=Dmax[dy]; /* farthest dx <= D:  q.x1 <= x0 + D and q.x0 >= x1 - D */
        i64 lo=cdiv(x1-D,qs), hi=fdiv(x0+D,qs)-1; lo=imax(lo,QL[Y]); hi=imin(hi,QR[Y]); if(hi<lo) continue;
        i64 c1=imin(hi,XA[Y])-lo+1; if(c1<0) c1=0; if(c1>hi-lo+1) c1=hi-lo+1;
        i64 c2=hi-imax(lo,XB[Y])+1; if(c2<0) c2=0; if(c2>hi-lo+1) c2=hi-lo+1;
        i64 s=c1+c2; if(s>hi-lo+1) s=hi-lo+1; /* (XA < XB always, so the two ranges are disjoint) */
        tot+=s; }
      tot=(tot/delta)*delta; if(tot>0) L[k++]=(int)tot; }
    qsort(L,k,4,desc);
    int *lv=malloc(4*(k+1)),*ct=malloc(4*(k+1)); int g=0; for(int x=0;x<k;x++){ if(g&&lv[g-1]==L[x]) ct[g-1]++; else {lv[g]=L[x];ct[g]=1;g++;} }
    lev[c]=lv; cnt[c]=ct; nl[c]=g; free(L); free(XA); free(XB); }
  int *ord=malloc(4*NP); for(int k=0;k<NP;k++) ord[k]=k; F_=f; I_=Pi; J_=Pj; qsort(ord,NP,4,byrank);
  FILE *o=fopen(argv[5],"wb"); int hdr[8]={NN,m,mq,mz,delta,NP,NC,0}; fwrite(hdr,4,8,o);
  for(int r=0;r<NP;r++){ fwrite(&f[ord[r]],4,1,o); fwrite(&par[ord[r]],4,1,o); }
  i64 tot=0,chk=0; for(int c=0;c<NC;c++){ fwrite(&nl[c],4,1,o); fwrite(lev[c],4,nl[c],o); fwrite(cnt[c],4,nl[c],o); for(int g=0;g<nl[c];g++){tot+=cnt[c][g]; chk+=(i64)cnt[c][g]*lev[c][g];} }
  fclose(o); printf("NP %d M2 %lld NC %d NQ %lld NZ %lld pairs %lld levelsum %lld\n",NP,(long long)M2,NC,(long long)NQ,(long long)NZ,(long long)tot,(long long)chk);
}
