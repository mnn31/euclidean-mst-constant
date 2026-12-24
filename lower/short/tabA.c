// Program A, part 1: integer tables for Lemma 2' (bitset method). All geometry in exact integer arithmetic.
// Units 1/N (N = 1280); A = (-N/2, 0), B = (N/2, 0); unit distance = N.
// usage: tabA m mq mz delta out.bin
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long ll;
static const ll N=1280, N2=1280LL*1280LL;
static ll isq(ll v){ ll r=(ll)sqrtl((long double)v); while(r*r>v) r--; while((r+1)*(r+1)<=v) r++; return r; }
static ll mx(ll a,ll b){return a>b?a:b;}
// rect [x0,x1]x[y0,y1] vs point / rect: max and min squared distances
static ll maxd2p(ll x0,ll x1,ll y0,ll y1,ll px,ll py){ ll dx=mx(llabs(x0-px),llabs(x1-px)), dy=mx(llabs(y0-py),llabs(y1-py)); return dx*dx+dy*dy; }
static ll mind2p(ll x0,ll x1,ll y0,ll y1,ll px,ll py){ ll dx=px<x0?x0-px:(px>x1?px-x1:0), dy=py<y0?y0-py:(py>y1?py-y1:0); return dx*dx+dy*dy; }
static ll maxd2r(ll a0,ll a1,ll b0,ll b1,ll c0,ll c1,ll d0,ll d1){ ll dx=mx(llabs(a1-c0),llabs(c1-a0)), dy=mx(llabs(b1-d0),llabs(d1-b0)); return dx*dx+dy*dy; }
static ll mind2r(ll a0,ll a1,ll b0,ll b1,ll c0,ll c1,ll d0,ll d1){ ll dx=c0>a1?c0-a1:(a0>c1?a0-c1:0), dy=d0>b1?d0-b1:(b0>d1?b0-d1:0); return dx*dx+dy*dy; }
static int *gf; static int *gi,*gj;
static int cmpr(const void*A,const void*B){ int a=*(int*)A,b=*(int*)B; if(gf[a]!=gf[b]) return gf[a]>gf[b]?-1:1; if(gi[a]!=gi[b]) return gi[a]<gi[b]?-1:1; return gj[a]<gj[b]?-1:(gj[a]>gj[b]); }
static int cmpd(const void*A,const void*B){ int a=*(int*)A,b=*(int*)B; return (a<b)-(a>b); }
int main(int argc,char**argv){
  int m=atoi(argv[1]), mq=atoi(argv[2]), mz=atoi(argv[3]), delta=atoi(argv[4]); ll cs=N/m, qs=N/mq, zs=N/mz;
  // fine P cells (Eriksson's P_n): x in [i, i+1], y in [j, j+1]
  int NP=0; int *pi=malloc(sizeof(int)*1920*1280),*pj=malloc(sizeof(int)*1920*1280);
  for(int i=0;i<1920;i++) for(int j=0;j<1280;j++) if(maxd2p(i,i+1,j,j+1,N/2,0)<=N2 && mind2p(i,i+1,j,j+1,-N/2,0)>=N2){pi[NP]=i;pj[NP]=j;NP++;}
  // column ranges of P cells (for f): rows lo[a]..hi[a]-1 in column a
  int lo[1920],hi[1920]; for(int a=0;a<1920;a++){lo[a]=-1;hi[a]=-1;} for(int x=0;x<NP;x++){ if(lo[pi[x]]<0) lo[pi[x]]=pj[x]; hi[pi[x]]=pj[x]+1; }
  int *f=malloc(sizeof(int)*NP);
  #pragma omp parallel for schedule(dynamic,4096)
  for(int x=0;x<NP;x++){ int i=pi[x],j=pj[x]; ll s=0; for(int a=0;a<1920;a++){ if(lo[a]<0) continue;
      // mirrored Q cell (a,l): x in [-a-1,-a]; maxd2r = (i+1+a+1)^2 + (|j-l|+1)^2 <= N2
      ll v=N2-(ll)(i+a+2)*(i+a+2); if(v<1) continue; ll v0=isq(v)-1; if(v0<0) continue; ll L=j-v0,H=j+v0+1; if(L<lo[a]) L=lo[a]; if(H>hi[a]) H=hi[a]; if(H>L) s+=H-L; }
    f[x]=(int)s; }
  ll M2=0; for(int x=0;x<NP;x++) M2+=f[x]; fprintf(stderr,"NP %d M2 %lld (Eriksson 1564729, 156557034408)\n",NP,M2);
  // coarse C cells
  int CI=1920/cs+1, CJ=1280/cs+1; int *cid=malloc(sizeof(int)*CI*CJ); for(int k=0;k<CI*CJ;k++) cid[k]=-1; int NC=0; int *cx=malloc(sizeof(int)*CI*CJ),*cy=malloc(sizeof(int)*CI*CJ);
  int *par=malloc(sizeof(int)*NP);
  for(int x=0;x<NP;x++){ int I=pi[x]/cs, J=pj[x]/cs, k=I*CJ+J; if(cid[k]<0){cid[k]=NC;cx[NC]=I;cy[NC]=J;NC++;} par[x]=cid[k]; }
  // Q cells
  int NQ=0; int *qx=malloc(sizeof(int)*8*mq*mq),*qy=malloc(sizeof(int)*8*mq*mq);
  for(ll X=-2*mq; X<mq; X++) for(ll Y=0; Y<mq; Y++){ ll x0=X*qs,x1=x0+qs,y0=Y*qs,y1=y0+qs; if(maxd2p(x0,x1,y0,y1,-N/2,0)<=N2 && mind2p(x0,x1,y0,y1,N/2,0)>=N2){qx[NQ]=x0;qy[NQ]=y0;NQ++;} }
  int WQ=(NQ+63)/64;
  // Z cells: y in [0, 2], x in [-3, 3]
  int NZ=0; int *zx=malloc(sizeof(int)*12*mz*mz),*zy=malloc(sizeof(int)*12*mz*mz);
  for(ll X=-3*mz; X<3*mz; X++) for(ll Y=0; Y<2*mz; Y++){ ll x0=X*zs,x1=x0+zs,y0=Y*zs,y1=y0+zs; if(mind2p(x0,x1,y0,y1,-N/2,0)>=N2 && mind2p(x0,x1,y0,y1,N/2,0)>=N2){zx[NZ]=x0;zy[NZ]=y0;NZ++;} }
  fprintf(stderr,"NC %d NQ %d NZ %d\n",NC,NQ,NZ);
  uint64_t *S2=calloc((size_t)NZ*WQ,8);
  #pragma omp parallel for schedule(dynamic)
  for(int w=0;w<NZ;w++) for(int q=0;q<NQ;q++) if(maxd2r(zx[w],zx[w]+zs,zy[w],zy[w]+zs,qx[q],qx[q]+qs,qy[q],qy[q]+qs)<=N2) S2[(size_t)w*WQ+(q>>6)]|=1ULL<<(q&63);
  int **lev=malloc(sizeof(int*)*NC), **cnt=malloc(sizeof(int*)*NC); int *nl=malloc(sizeof(int)*NC);
  #pragma omp parallel for schedule(dynamic)
  for(int c=0;c<NC;c++){ ll a0=(ll)cx[c]*cs,a1=a0+cs,b0=(ll)cy[c]*cs,b1=b0+cs; uint64_t *out=calloc(WQ,8);
    for(int q=0;q<NQ;q++) if(mind2r(a0,a1,b0,b1,qx[q],qx[q]+qs,qy[q],qy[q]+qs)>=N2) out[q>>6]|=1ULL<<(q&63);
    int *L=malloc(sizeof(int)*NZ); int k=0;
    for(int w=0;w<NZ;w++){ if(maxd2r(a0,a1,b0,b1,zx[w],zx[w]+zs,zy[w],zy[w]+zs)>N2) continue; int s=0; uint64_t *S=S2+(size_t)w*WQ; for(int x=0;x<WQ;x++) s+=__builtin_popcountll(S[x]&out[x]); s=(s/delta)*delta; if(s>0) L[k++]=s; }
    qsort(L,k,sizeof(int),cmpd);
    int g=0; int *lv=malloc(sizeof(int)*(k+1)),*ct=malloc(sizeof(int)*(k+1)); for(int x=0;x<k;x++){ if(g>0&&lv[g-1]==L[x]) ct[g-1]++; else {lv[g]=L[x];ct[g]=1;g++;} }
    lev[c]=lv; cnt[c]=ct; nl[c]=g; free(L); free(out); }
  // rank order (-f, i, j)
  int *ord=malloc(sizeof(int)*NP); for(int x=0;x<NP;x++) ord[x]=x; gf=f; gi=pi; gj=pj; qsort(ord,NP,sizeof(int),cmpr);
  FILE *o=fopen(argv[5],"wb"); int hdr[8]={(int)N,m,mq,mz,delta,NP,NC,0}; fwrite(hdr,4,8,o);
  for(int r=0;r<NP;r++){ int x=ord[r]; fwrite(&f[x],4,1,o); fwrite(&par[x],4,1,o); }
  ll tot=0,chk=0; for(int c=0;c<NC;c++){ fwrite(&nl[c],4,1,o); fwrite(lev[c],4,nl[c],o); fwrite(cnt[c],4,nl[c],o); for(int g=0;g<nl[c];g++){ tot+=cnt[c][g]; chk+=(ll)cnt[c][g]*lev[c][g]; } }
  fclose(o); fprintf(stderr,"bridge pairs %lld, sum of levels %lld\n",tot,chk);
  printf("NP %d M2 %lld NC %d NQ %d NZ %d pairs %lld levelsum %lld\n",NP,M2,NC,NQ,NZ,tot,chk);
}
