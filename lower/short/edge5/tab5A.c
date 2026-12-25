/* Program A, part 1 (5-edge version): integer tables for Lemma 2'' (bitset method).
   Units 1/N, N = 1280; A = (-N/2,0), B = (N/2,0).  Stage 1 as in tabA.c; each bridge cell w also records its parent W
   (mesh mw).  Stage 2: for each needed pair (C2, W), with C2 the parent of C at mesh m2, the Z cells u (mesh mu)
   surely within 1 of all of W and surely at distance >= 1 from all of C2, and
     k2(C2,W,u) = # Q2 cells (mesh mq2) surely within 1 of all of u, surely >= 1 from all of C2 and from all of W.
   usage: tab5A m mq mz delta m2 mw mu mq2 delta2 out.bin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long ll;
static const ll N=1280, N2=1280LL*1280LL;
static ll isq(ll v){ ll r=(ll)sqrtl((long double)v); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r; }
static ll mx(ll a,ll b){return a>b?a:b;}
static ll fl(ll a,ll b){ ll q=a/b; if((a%b)&&((a<0)!=(b<0))) q--; return q; }
static ll maxd2p(ll x0,ll x1,ll y0,ll y1,ll px,ll py){ ll dx=mx(llabs(x0-px),llabs(x1-px)), dy=mx(llabs(y0-py),llabs(y1-py)); return dx*dx+dy*dy; }
static ll mind2p(ll x0,ll x1,ll y0,ll y1,ll px,ll py){ ll dx=px<x0?x0-px:(px>x1?px-x1:0), dy=py<y0?y0-py:(py>y1?py-y1:0); return dx*dx+dy*dy; }
static ll maxd2r(ll a0,ll a1,ll b0,ll b1,ll c0,ll c1,ll d0,ll d1){ ll dx=mx(llabs(a1-c0),llabs(c1-a0)), dy=mx(llabs(b1-d0),llabs(d1-b0)); return dx*dx+dy*dy; }
static ll mind2r(ll a0,ll a1,ll b0,ll b1,ll c0,ll c1,ll d0,ll d1){ ll dx=c0>a1?c0-a1:(a0>c1?a0-c1:0), dy=d0>b1?d0-b1:(b0>d1?b0-d1:0); return dx*dx+dy*dy; }
typedef struct { int n; int *x,*y; ll s; } Cells;
static Cells mkQ(int mq){ Cells c; ll s=N/mq; c.s=s; c.x=malloc(4*8*(size_t)mq*mq); c.y=malloc(4*8*(size_t)mq*mq); c.n=0;
  for(ll X=-2*mq;X<mq;X++) for(ll Y=0;Y<mq;Y++){ ll x0=X*s,y0=Y*s; if(maxd2p(x0,x0+s,y0,y0+s,-N/2,0)<=N2&&mind2p(x0,x0+s,y0,y0+s,N/2,0)>=N2){c.x[c.n]=x0;c.y[c.n]=y0;c.n++;} } return c; }
static Cells mkZ(int mz){ Cells c; ll s=N/mz; c.s=s; c.x=malloc(4*12*(size_t)mz*mz); c.y=malloc(4*12*(size_t)mz*mz); c.n=0;
  for(ll X=-3*mz;X<3*mz;X++) for(ll Y=0;Y<2*mz;Y++){ ll x0=X*s,y0=Y*s; if(mind2p(x0,x0+s,y0,y0+s,-N/2,0)>=N2&&mind2p(x0,x0+s,y0,y0+s,N/2,0)>=N2){c.x[c.n]=x0;c.y[c.n]=y0;c.n++;} } return c; }
static uint64_t* inbits(Cells z, Cells q, int W){ uint64_t *S=calloc((size_t)z.n*W,8);
  #pragma omp parallel for schedule(dynamic)
  for(int w=0;w<z.n;w++) for(int k=0;k<q.n;k++) if(maxd2r(z.x[w],z.x[w]+z.s,z.y[w],z.y[w]+z.s,q.x[k],q.x[k]+q.s,q.y[k],q.y[k]+q.s)<=N2) S[(size_t)w*W+(k>>6)]|=1ULL<<(k&63);
  return S; }
static void outbits(uint64_t *o,ll a0,ll a1,ll b0,ll b1,Cells q,int W){ memset(o,0,8*W); for(int k=0;k<q.n;k++) if(mind2r(a0,a1,b0,b1,q.x[k],q.x[k]+q.s,q.y[k],q.y[k]+q.s)>=N2) o[k>>6]|=1ULL<<(k&63); }
static int *gf,*gi,*gj;
static int cmpr(const void*A,const void*B){ int a=*(int*)A,b=*(int*)B; if(gf[a]!=gf[b]) return gf[a]>gf[b]?-1:1; if(gi[a]!=gi[b]) return gi[a]<gi[b]?-1:1; return gj[a]<gj[b]?-1:(gj[a]>gj[b]); }
typedef struct { int k; int wx, wy; } KW;
static int cmpkw(const void*A,const void*B){ const KW*a=A,*b=B; if(a->k!=b->k) return a->k>b->k?-1:1; if(a->wx!=b->wx) return a->wx<b->wx?-1:1; return (a->wy>b->wy)-(a->wy<b->wy); }
static int cmpd(const void*a,const void*b){ return (*(int*)a<*(int*)b)-(*(int*)a>*(int*)b); }
typedef struct { int c2, wx, wy; } PK;
static int cmppk(const void*A,const void*B){ const PK*a=A,*b=B; if(a->c2!=b->c2) return a->c2<b->c2?-1:1; if(a->wx!=b->wx) return a->wx<b->wx?-1:1; return (a->wy>b->wy)-(a->wy<b->wy); }
int main(int argc,char**argv){
  int m=atoi(argv[1]),mq=atoi(argv[2]),mz=atoi(argv[3]),delta=atoi(argv[4]),m2=atoi(argv[5]),mw=atoi(argv[6]),mu=atoi(argv[7]),mq2=atoi(argv[8]),delta2=atoi(argv[9]);
  ll cs=N/m, cs2=N/m2, ws=N/mw;
  int NP=0; int *pi=malloc(4*1920*1280),*pj=malloc(4*1920*1280);
  for(int i=0;i<1920;i++) for(int j=0;j<1280;j++) if(maxd2p(i,i+1,j,j+1,N/2,0)<=N2&&mind2p(i,i+1,j,j+1,-N/2,0)>=N2){pi[NP]=i;pj[NP]=j;NP++;}
  int lo[1920],hi[1920]; for(int a=0;a<1920;a++){lo[a]=-1;hi[a]=-1;} for(int x=0;x<NP;x++){ if(lo[pi[x]]<0) lo[pi[x]]=pj[x]; hi[pi[x]]=pj[x]+1; }
  int *f=malloc(4*NP);
  #pragma omp parallel for schedule(dynamic,4096)
  for(int x=0;x<NP;x++){ int i=pi[x],j=pj[x]; ll s=0; for(int a=0;a<1920;a++){ if(lo[a]<0) continue; ll v=N2-(ll)(i+a+2)*(i+a+2); if(v<1) continue; ll v0=isq(v)-1; if(v0<0) continue; ll L=j-v0,H=j+v0+1; if(L<lo[a]) L=lo[a]; if(H>hi[a]) H=hi[a]; if(H>L) s+=H-L; } f[x]=(int)s; }
  int CJ=1280/cs+1, CI=1920/cs+1; int *cid=malloc(4*CI*CJ); for(int k=0;k<CI*CJ;k++) cid[k]=-1; int NC=0; int *cx=malloc(4*CI*CJ),*cy=malloc(4*CI*CJ),*par=malloc(4*NP);
  for(int x=0;x<NP;x++){ int I=pi[x]/cs,J=pj[x]/cs,k=I*CJ+J; if(cid[k]<0){cid[k]=NC;cx[NC]=I;cy[NC]=J;NC++;} par[x]=cid[k]; }
  int *c2of=malloc(4*NC); for(int c=0;c<NC;c++) c2of[c]=(int)((ll)cx[c]*cs/cs2)*100000+(int)((ll)cy[c]*cs/cs2);  /* C2 key = I2*1e5 + J2 */
  Cells Q=mkQ(mq), Z=mkZ(mz), Q2=mkQ(mq2), U=mkZ(mu); int WQ=(Q.n+63)/64, WQ2=(Q2.n+63)/64;
  fprintf(stderr,"NP %d NC %d |Q| %d |Z| %d |Q2| %d |U| %d\n",NP,NC,Q.n,Z.n,Q2.n,U.n);
  uint64_t *S1=inbits(Z,Q,WQ);
  /* stage 1 */
  KW **gl=malloc(8*NC); int **gc=malloc(8*NC); int *ng=malloc(4*NC); PK **plist=malloc(8*NC); int *npl=malloc(4*NC);
  #pragma omp parallel
  { uint64_t *o=malloc(8*WQ); KW *L=malloc(sizeof(KW)*Z.n);
    #pragma omp for schedule(dynamic)
    for(int c=0;c<NC;c++){ ll a0=(ll)cx[c]*cs,a1=a0+cs,b0=(ll)cy[c]*cs,b1=b0+cs; outbits(o,a0,a1,b0,b1,Q,WQ); int k=0;
      for(int w=0;w<Z.n;w++){ if(maxd2r(a0,a1,b0,b1,Z.x[w],Z.x[w]+Z.s,Z.y[w],Z.y[w]+Z.s)>N2) continue; int s=0; uint64_t *S=S1+(size_t)w*WQ; for(int x=0;x<WQ;x++) s+=__builtin_popcountll(S[x]&o[x]);
        s=(s/delta)*delta; if(s>0){ L[k].k=s; L[k].wx=(int)fl(Z.x[w],ws); L[k].wy=(int)fl(Z.y[w],ws); k++; } }
      qsort(L,k,sizeof(KW),cmpkw);
      KW *G=malloc(sizeof(KW)*(k+1)); int *Gc=malloc(4*(k+1)); int g=0; for(int x=0;x<k;x++){ if(g&&G[g-1].k==L[x].k&&G[g-1].wx==L[x].wx&&G[g-1].wy==L[x].wy) Gc[g-1]++; else {G[g]=L[x];Gc[g]=1;g++;} }
      gl[c]=G; gc[c]=Gc; ng[c]=g;
      PK *P=malloc(sizeof(PK)*(g+1)); int np=0; for(int x=0;x<g;x++){ P[np].c2=c2of[c]; P[np].wx=G[x].wx; P[np].wy=G[x].wy; np++; }
      qsort(P,np,sizeof(PK),cmppk); int u=0; for(int x=0;x<np;x++) if(u==0||cmppk(&P[u-1],&P[x])!=0) P[u++]=P[x]; plist[c]=realloc(P,sizeof(PK)*(u+1)); npl[c]=u; }
    free(o); free(L); }
  free(S1);
  /* collect unique pairs */
  ll tot=0; for(int c=0;c<NC;c++) tot+=npl[c]; PK *AP=malloc(sizeof(PK)*tot); ll q=0; for(int c=0;c<NC;c++){ memcpy(AP+q,plist[c],sizeof(PK)*npl[c]); q+=npl[c]; free(plist[c]); }
  qsort(AP,tot,sizeof(PK),cmppk); ll NPr=0; for(ll x=0;x<tot;x++) if(NPr==0||cmppk(&AP[NPr-1],&AP[x])!=0) AP[NPr++]=AP[x];
  fprintf(stderr,"stage-1 groups %lld, stage-2 pairs %lld\n",tot,NPr);
  /* stage 2 */
  uint64_t *S2=inbits(U,Q2,WQ2);
  FILE *tmpf=tmpfile(); ll chk2=0; const ll CH=8192;
  int **kl2=malloc(8*CH),**kc2=malloc(8*CH); int *nk2=malloc(4*CH);
  for(ll base=0;base<NPr;base+=CH){ ll top=base+CH<NPr?base+CH:NPr;
  #pragma omp parallel
  { uint64_t *oc=malloc(8*WQ2),*ow=malloc(8*WQ2); int *L=malloc(4*U.n); int lastc2=-1;
    #pragma omp for schedule(dynamic,16)
    for(ll p=base;p<top;p++){ int I2=AP[p].c2/100000, J2=AP[p].c2%100000; ll a0=(ll)I2*cs2,a1=a0+cs2,b0=(ll)J2*cs2,b1=b0+cs2;
      if(AP[p].c2!=lastc2){ outbits(oc,a0,a1,b0,b1,Q2,WQ2); lastc2=AP[p].c2; }
      ll w0=(ll)AP[p].wx*ws,w1=w0+ws,v0=(ll)AP[p].wy*ws,v1=v0+ws; outbits(ow,w0,w1,v0,v1,Q2,WQ2); for(int x=0;x<WQ2;x++) ow[x]&=oc[x];
      int k=0;
      for(int u=0;u<U.n;u++){ ll u0=U.x[u],u1=u0+U.s,y0=U.y[u],y1=y0+U.s; if(maxd2r(w0,w1,v0,v1,u0,u1,y0,y1)>N2) continue; if(mind2r(a0,a1,b0,b1,u0,u1,y0,y1)<N2) continue;
        int s=0; uint64_t *S=S2+(size_t)u*WQ2; for(int x=0;x<WQ2;x++) s+=__builtin_popcountll(S[x]&ow[x]); s=(s/delta2)*delta2; if(s>0) L[k++]=s; }
      qsort(L,k,4,cmpd); int *lv=malloc(4*(k+1)),*ct=malloc(4*(k+1)); int g=0; for(int x=0;x<k;x++){ if(g&&lv[g-1]==L[x]) ct[g-1]++; else {lv[g]=L[x];ct[g]=1;g++;} }
      kl2[p-base]=lv; kc2[p-base]=ct; nk2[p-base]=g; }
    free(oc); free(ow); free(L); }
    for(ll p=base;p<top;p++){ ll i=p-base; fwrite(&nk2[i],4,1,tmpf); fwrite(kl2[i],4,nk2[i],tmpf); fwrite(kc2[i],4,nk2[i],tmpf); for(int g=0;g<nk2[i];g++) chk2+=(ll)kl2[i][g]*kc2[i][g]; free(kl2[i]); free(kc2[i]); }
  }
  free(S2);
  /* output */
  int *ord=malloc(4*NP); for(int x=0;x<NP;x++) ord[x]=x; gf=f; gi=pi; gj=pj; qsort(ord,NP,4,cmpr);
  FILE *out=fopen(argv[10],"wb"); int hdr[12]={(int)N,m,mq,mz,delta,m2,mw,mu,mq2,delta2,NP,NC}; fwrite(hdr,4,12,out); fwrite(&NPr,8,1,out);
  for(int r=0;r<NP;r++){ fwrite(&f[ord[r]],4,1,out); fwrite(&par[ord[r]],4,1,out); }
  ll chk1=0;
  for(int c=0;c<NC;c++){ fwrite(&ng[c],4,1,out);
    for(int g=0;g<ng[c];g++){ PK key={c2of[c],gl[c][g].wx,gl[c][g].wy}; ll lo_=0,hi_=NPr-1; while(lo_<hi_){ ll mid=(lo_+hi_)/2; if(cmppk(&AP[mid],&key)<0) lo_=mid+1; else hi_=mid; }
      int pid=(int)lo_; int rec[3]={gl[c][g].k,gc[c][g],pid}; fwrite(rec,4,3,out); chk1+=(ll)gl[c][g].k*gc[c][g]+pid; } }
  { rewind(tmpf); char *buf=malloc(1<<24); size_t r; while((r=fread(buf,1,1<<24,tmpf))>0) fwrite(buf,1,r,out); free(buf); fclose(tmpf); }
  fclose(out);
  printf("NP %d NC %d groups %lld pairs %lld chk1 %lld chk2 %lld\n",NP,NC,tot,NPr,chk1,chk2);
}
