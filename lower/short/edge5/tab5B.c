/* Program B, part 1 (5-edge): the same tables as tab5A, computed independently by per-row integer intervals
   (no bitsets).  Same binary layout, so the files can be compared byte for byte.
   usage: tab5B m mq mz delta m2 mw mu mq2 delta2 out.bin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long i64;
#define NN 1280
static const i64 N2=(i64)NN*NN;
static i64 rfl(i64 v){ if(v<0) return -1; i64 r=(i64)floor(sqrt((double)v)); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r; }
static i64 rce(i64 v){ if(v<=0) return 0; i64 r=rfl(v); return r*r==v?r:r+1; }
static i64 fdiv(i64 a,i64 b){ i64 q=a/b; if((a%b!=0)&&((a<0)!=(b<0))) q--; return q; }
static i64 cdiv(i64 a,i64 b){ return -fdiv(-a,b); }
static i64 imax(i64 a,i64 b){return a>b?a:b;} static i64 imin(i64 a,i64 b){return a<b?a:b;}
static i64 *Dmax,*Gmin;
/* Q-type rows at mesh qs: X interval [QL,QR] of cells surely in B(A) and surely >= 1 from B */
static void qrows(int mq,i64 *QL,i64 *QR){ i64 qs=NN/mq;
  for(i64 Y=0;Y<mq;Y++){ i64 y0=Y*qs,y1=y0+qs; QL[Y]=1;QR[Y]=0; int seen=0,gap=0;
    for(i64 X=-2*mq;X<mq;X++){ i64 x0=X*qs,x1=x0+qs; i64 fdx=imax(llabs(x0+640),llabs(x1+640)); int in1=fdx*fdx+y1*y1<=N2;
      i64 ndx=(640<x0)?x0-640:((640>x1)?640-x1:0); int in2=ndx*ndx+y0*y0>=N2;
      if(in1&&in2){ if(!seen){QL[Y]=X;seen=1;} else if(gap){fprintf(stderr,"not an interval\n");exit(1);} QR[Y]=X; } else if(seen) gap=1; } } }
/* near interval of a rectangle [a0,a1]x[b0,b1] in Q row Y (mesh qs): X in (XA,XB) are within distance < 1 of some point */
static void nearrow(i64 a0,i64 a1,i64 b0,i64 b1,i64 qs,i64 Y,i64 *XA,i64 *XB){ i64 y0=Y*qs,y1=y0+qs; i64 gy=(y0>b1)?y0-b1:((b0>y1)?b0-y1:0);
  if(gy>=NN){ *XA=(i64)1<<40; *XB=-((i64)1<<40); return; } i64 G=Gmin[gy]; *XA=fdiv(a0-G,qs)-1; *XB=cdiv(a1+G,qs); }
/* surely-within interval of a rectangle in Q row Y: X in [lo,hi] */
static int inrow(i64 x0,i64 x1,i64 z0,i64 z1,i64 qs,i64 Y,i64 *lo,i64 *hi){ i64 qy0=Y*qs,qy1=qy0+qs; i64 dy=imax(llabs(qy1-z0),llabs(z1-qy0)); if(dy>NN) return 0;
  i64 D=Dmax[dy]; *lo=cdiv(x1-D,qs); *hi=fdiv(x0+D,qs)-1; return *hi>=*lo; }
static i64 cnt_le(i64 lo,i64 hi,i64 A){ i64 v=imin(hi,A)-lo+1; return v<0?0:v; }      /* # X in [lo,hi], X <= A */
static i64 cnt_ge(i64 lo,i64 hi,i64 B){ i64 v=hi-imax(lo,B)+1; return v<0?0:v; }      /* # X in [lo,hi], X >= B */
static i64 cnt_far(i64 lo,i64 hi,i64 A,i64 B){ if(A>=B) return hi-lo+1; i64 s=cnt_le(lo,hi,A)+cnt_ge(lo,hi,B); return s; }  /* outside (A,B) */
static int *F_,*I_,*J_;
static int byrank(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; if(F_[x]!=F_[y]) return F_[x]>F_[y]?-1:1; if(I_[x]!=I_[y]) return I_[x]<I_[y]?-1:1; return (J_[x]>J_[y])-(J_[x]<J_[y]); }
static int desc(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; return (x<y)-(x>y); }
typedef struct { int k, wx, wy; } KW;
static int kwcmp(const void*A,const void*B){ const KW*a=A,*b=B; if(a->k!=b->k) return a->k>b->k?-1:1; if(a->wx!=b->wx) return a->wx<b->wx?-1:1; return (a->wy>b->wy)-(a->wy<b->wy); }
typedef struct { int c2, wx, wy; } PK;
static int pkcmp(const void*A,const void*B){ const PK*a=A,*b=B; if(a->c2!=b->c2) return a->c2<b->c2?-1:1; if(a->wx!=b->wx) return a->wx<b->wx?-1:1; return (a->wy>b->wy)-(a->wy<b->wy); }
int main(int argc,char**argv){
  int m=atoi(argv[1]),mq=atoi(argv[2]),mz=atoi(argv[3]),delta=atoi(argv[4]),m2=atoi(argv[5]),mw=atoi(argv[6]),mu=atoi(argv[7]),mq2=atoi(argv[8]),delta2=atoi(argv[9]);
  i64 cs=NN/m,qs=NN/mq,zs=NN/mz,cs2=NN/m2,ws=NN/mw,us=NN/mu,qs2=NN/mq2;
  Dmax=malloc(8*(NN+1)); Gmin=malloc(8*(NN+1)); for(i64 d=0;d<=NN;d++){ Dmax[d]=rfl(N2-d*d); Gmin[d]=rce(N2-d*d); }
  int jlo[1920],jhi[1920]; int NP=0;
  for(int i=0;i<1920;i++){ i64 dx=imax(llabs(i-640),llabs(i+1-640)); i64 top=rfl(N2-dx*dx)-1, bot=rce(N2-(i64)(i+640)*(i+640)); if(top>1279) top=1279;
    if(top<bot){jlo[i]=jhi[i]=0;} else {jlo[i]=(int)bot; jhi[i]=(int)top+1; NP+=jhi[i]-jlo[i];} }
  int *Pi=malloc(4*NP),*Pj=malloc(4*NP),*f=malloc(4*NP); { int k=0; for(int i=0;i<1920;i++) for(int j=jlo[i];j<jhi[i];j++){Pi[k]=i;Pj[k]=j;k++;} }
  #pragma omp parallel for schedule(dynamic,2048)
  for(int k=0;k<NP;k++){ int i=Pi[k],j=Pj[k]; i64 tot=0; for(int a=0;a<1920;a++){ if(jhi[a]<=jlo[a]) continue; i64 r=N2-(i64)(i+a+2)*(i+a+2); if(r<1) break; i64 w=rfl(r)-1; if(w<0) continue;
      i64 L=imax(jlo[a],j-w),H=imin(jhi[a]-1,j+w); if(H>=L) tot+=H-L+1; } f[k]=(int)tot; }
  int CI=1920/cs+2,CJ=1280/cs+2; int *cidx=malloc(4*CI*CJ); for(int x=0;x<CI*CJ;x++) cidx[x]=-1; int *Cx=malloc(4*CI*CJ),*Cy=malloc(4*CI*CJ),NC=0,*par=malloc(4*NP);
  for(int k=0;k<NP;k++){ int I=Pi[k]/cs,J=Pj[k]/cs,key=I*CJ+J; if(cidx[key]<0){cidx[key]=NC;Cx[NC]=I;Cy[NC]=J;NC++;} par[k]=cidx[key]; }
  i64 *QL=malloc(8*mq),*QR=malloc(8*mq); qrows(mq,QL,QR); i64 *QL2=malloc(8*mq2),*QR2=malloc(8*mq2); qrows(mq2,QL2,QR2);
  /* Z cells (mesh zs) and U cells (mesh us) */
  int *Zx=malloc(4*12*(size_t)mz*mz),*Zy=malloc(4*12*(size_t)mz*mz); i64 NZ=0;
  for(i64 X=-3*mz;X<3*mz;X++) for(i64 Y=0;Y<2*mz;Y++){ i64 x0=X*zs,x1=x0+zs,y0=Y*zs; i64 da=(-640<x0)?x0+640:((-640>x1)?-640-x1:0), db=(640<x0)?x0-640:((640>x1)?640-x1:0); if(da*da+y0*y0>=N2&&db*db+y0*y0>=N2){Zx[NZ]=(int)x0;Zy[NZ]=(int)y0;NZ++;} }
  int *Ux=malloc(4*12*(size_t)mu*mu),*Uy=malloc(4*12*(size_t)mu*mu); i64 NU=0;
  for(i64 X=-3*mu;X<3*mu;X++) for(i64 Y=0;Y<2*mu;Y++){ i64 x0=X*us,x1=x0+us,y0=Y*us; i64 da=(-640<x0)?x0+640:((-640>x1)?-640-x1:0), db=(640<x0)?x0-640:((640>x1)?640-x1:0); if(da*da+y0*y0>=N2&&db*db+y0*y0>=N2){Ux[NU]=(int)x0;Uy[NU]=(int)y0;NU++;} }
  KW **GL=malloc(8*NC); int **GC=malloc(8*NC); int *NG=malloc(4*NC); int *c2k=malloc(4*NC);
  for(int c=0;c<NC;c++) c2k[c]=(int)((i64)Cx[c]*cs/cs2)*100000+(int)((i64)Cy[c]*cs/cs2);
  #pragma omp parallel
  { i64 *XA=malloc(8*mq),*XB=malloc(8*mq); KW *L=malloc(sizeof(KW)*NZ);
    #pragma omp for schedule(dynamic)
    for(int c=0;c<NC;c++){ i64 a0=(i64)Cx[c]*cs,a1=a0+cs,b0=(i64)Cy[c]*cs,b1=b0+cs; for(i64 Y=0;Y<mq;Y++) nearrow(a0,a1,b0,b1,qs,Y,&XA[Y],&XB[Y]);
      int k=0;
      for(i64 w=0;w<NZ;w++){ i64 x0=Zx[w],x1=x0+zs,y0=Zy[w],y1=y0+zs; i64 fx=imax(llabs(x1-a0),llabs(a1-x0)),fy=imax(llabs(y1-b0),llabs(b1-y0)); if(fx*fx+fy*fy>N2) continue;
        i64 tot=0; for(i64 Y=0;Y<mq;Y++){ if(QR[Y]<QL[Y]) continue; i64 lo,hi; if(!inrow(x0,x1,y0,y1,qs,Y,&lo,&hi)) continue; lo=imax(lo,QL[Y]); hi=imin(hi,QR[Y]); if(hi<lo) continue; tot+=cnt_far(lo,hi,XA[Y],XB[Y]); }
        tot=(tot/delta)*delta; if(tot>0){ L[k].k=(int)tot; L[k].wx=(int)fdiv(x0,ws); L[k].wy=(int)fdiv(y0,ws); k++; } }
      qsort(L,k,sizeof(KW),kwcmp);
      KW *G=malloc(sizeof(KW)*(k+1)); int *Gc=malloc(4*(k+1)); int g=0; for(int x=0;x<k;x++){ if(g&&G[g-1].k==L[x].k&&G[g-1].wx==L[x].wx&&G[g-1].wy==L[x].wy) Gc[g-1]++; else {G[g]=L[x];Gc[g]=1;g++;} }
      GL[c]=G; GC[c]=Gc; NG[c]=g; }
    free(XA); free(XB); free(L); }
  i64 tot=0; for(int c=0;c<NC;c++) tot+=NG[c];
  /* distinct (C2, W) per C, then globally */
  i64 cap=0; PK **pl=malloc(8*NC); int *npl=malloc(4*NC);
  #pragma omp parallel for schedule(dynamic)
  for(int c=0;c<NC;c++){ PK *P=malloc(sizeof(PK)*(NG[c]+1)); for(int g=0;g<NG[c];g++){ P[g].c2=c2k[c]; P[g].wx=GL[c][g].wx; P[g].wy=GL[c][g].wy; }
    qsort(P,NG[c],sizeof(PK),pkcmp); int u=0; for(int g=0;g<NG[c];g++) if(u==0||pkcmp(&P[u-1],&P[g])!=0) P[u++]=P[g]; pl[c]=P; npl[c]=u; }
  for(int c=0;c<NC;c++) cap+=npl[c]; PK *AP=malloc(sizeof(PK)*(cap+1)); i64 q=0; for(int c=0;c<NC;c++){ memcpy(AP+q,pl[c],sizeof(PK)*npl[c]); q+=npl[c]; free(pl[c]); }
  tot=cap;
  qsort(AP,tot,sizeof(PK),pkcmp); i64 NPr=0; for(i64 x=0;x<tot;x++) if(NPr==0||pkcmp(&AP[NPr-1],&AP[x])!=0) AP[NPr++]=AP[x];
  fprintf(stderr,"groups %lld pairs %lld\n",(long long)tot,(long long)NPr);
  FILE *tmpf=tmpfile(); i64 chk2=0; const i64 CH=8192;
  int **K2=malloc(8*CH),**K2c=malloc(8*CH); int *NK2=malloc(4*CH);
  for(i64 base=0;base<NPr;base+=CH){ i64 top=base+CH<NPr?base+CH:NPr;
  #pragma omp parallel
  { i64 *XAc=malloc(8*mq2),*XBc=malloc(8*mq2),*XAw=malloc(8*mq2),*XBw=malloc(8*mq2); int *L=malloc(4*NU); int last=-1;
    #pragma omp for schedule(dynamic,16)
    for(i64 p=base;p<top;p++){ i64 I2=AP[p].c2/100000,J2=AP[p].c2%100000; i64 a0=I2*cs2,a1=a0+cs2,b0=J2*cs2,b1=b0+cs2; i64 w0=(i64)AP[p].wx*ws,w1=w0+ws,v0=(i64)AP[p].wy*ws,v1=v0+ws;
      if(AP[p].c2!=last){ for(i64 Y=0;Y<mq2;Y++) nearrow(a0,a1,b0,b1,qs2,Y,&XAc[Y],&XBc[Y]); last=AP[p].c2; }
      for(i64 Y=0;Y<mq2;Y++) nearrow(w0,w1,v0,v1,qs2,Y,&XAw[Y],&XBw[Y]);
      int k=0;
      for(i64 u=0;u<NU;u++){ i64 x0=Ux[u],x1=x0+us,y0=Uy[u],y1=y0+us;
        i64 fx=imax(llabs(x1-w0),llabs(w1-x0)),fy=imax(llabs(y1-v0),llabs(v1-y0)); if(fx*fx+fy*fy>N2) continue;
        i64 gx=(x0>a1)?x0-a1:((a0>x1)?a0-x1:0), gy=(y0>b1)?y0-b1:((b0>y1)?b0-y1:0); if(gx*gx+gy*gy<N2) continue;
        i64 s=0;
        for(i64 Y=0;Y<mq2;Y++){ if(QR2[Y]<QL2[Y]) continue; i64 lo,hi; if(!inrow(x0,x1,y0,y1,qs2,Y,&lo,&hi)) continue; lo=imax(lo,QL2[Y]); hi=imin(hi,QR2[Y]); if(hi<lo) continue;
          i64 n=hi-lo+1; i64 nc=n-cnt_far(lo,hi,XAc[Y],XBc[Y]), nw=n-cnt_far(lo,hi,XAw[Y],XBw[Y]);
          i64 l2=imax(imax(lo,XAc[Y]+1),XAw[Y]+1), h2=imin(imin(hi,XBc[Y]-1),XBw[Y]-1); i64 nb=(h2>=l2)?h2-l2+1:0;
          s+=n-nc-nw+nb; }
        s=(s/delta2)*delta2; if(s>0) L[k++]=(int)s; }
      qsort(L,k,4,desc); int *lv=malloc(4*(k+1)),*ct=malloc(4*(k+1)); int g=0; for(int x=0;x<k;x++){ if(g&&lv[g-1]==L[x]) ct[g-1]++; else {lv[g]=L[x];ct[g]=1;g++;} }
      K2[p-base]=lv; K2c[p-base]=ct; NK2[p-base]=g; }
    free(L); free(XAc); free(XBc); free(XAw); free(XBw); }
    for(i64 p=base;p<top;p++){ i64 i=p-base; fwrite(&NK2[i],4,1,tmpf); fwrite(K2[i],4,NK2[i],tmpf); fwrite(K2c[i],4,NK2[i],tmpf); for(int g=0;g<NK2[i];g++) chk2+=(i64)K2[i][g]*K2c[i][g]; free(K2[i]); free(K2c[i]); }
  }
  int *ord=malloc(4*NP); for(int k=0;k<NP;k++) ord[k]=k; F_=f; I_=Pi; J_=Pj; qsort(ord,NP,4,byrank);
  FILE *o=fopen(argv[10],"wb"); int hdr[12]={NN,m,mq,mz,delta,m2,mw,mu,mq2,delta2,NP,NC}; fwrite(hdr,4,12,o); fwrite(&NPr,8,1,o);
  for(int r=0;r<NP;r++){ fwrite(&f[ord[r]],4,1,o); fwrite(&par[ord[r]],4,1,o); }
  i64 chk1=0;
  for(int c=0;c<NC;c++){ fwrite(&NG[c],4,1,o);
    for(int g=0;g<NG[c];g++){ PK key={c2k[c],GL[c][g].wx,GL[c][g].wy}; PK *hit=bsearch(&key,AP,NPr,sizeof(PK),pkcmp); int pid=(int)(hit-AP);
      int rec[3]={GL[c][g].k,GC[c][g],pid}; fwrite(rec,4,3,o); chk1+=(i64)GL[c][g].k*GC[c][g]+pid; } }
  { rewind(tmpf); char *buf=malloc(1<<24); size_t r; while((r=fread(buf,1,1<<24,tmpf))>0) fwrite(buf,1,r,o); free(buf); fclose(tmpf); }
  fclose(o); printf("NP %d NC %d groups %lld pairs %lld chk1 %lld chk2 %lld\n",NP,NC,(long long)tot,(long long)NPr,(long long)chk1,(long long)chk2);
}
