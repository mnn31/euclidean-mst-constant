"""Test that can fail: run the frozen search (search file, NOTE.md rules) on Poisson points of intensity t
outside D_o, upper half-plane only, and report the failure rate of the upper search. usage: simulate.py FILE i1,i2,.. NSAMP"""
import sys, numpy as np
fn=sys.argv[1]; nodes=[int(x) for x in sys.argv[2].split(',')]; NS=int(sys.argv[3])
f=open(fn); hd=f.readline().split(); N,S,XN,MOVES=int(hd[3]),int(hd[5]),int(hd[7]),int(hd[9]); H=S*N; R2N=2*N+2; BIG=10**9
x=f.readline().split(); F1=list(map(int,x[2:])); rk1=np.full((H+1,H+1),BIG); 
for k,c in enumerate(F1): rk1[c//H,c%H]=k
rk={m:np.full((XN,N,XN,R2N),BIG) for m in range(2,MOVES+1)}
for l in f:
    x=l.split(); ma,mb,c,d,n=map(int,x[1:6]); cells=list(map(int,x[6:]))
    for m in range(ma,mb+1):
        for k,cc in enumerate(cells): rk[m][c,d,cc//N,cc%N]=k
rng=np.random.default_rng(2024)
for node in nodes:
    t=node*node/1024; fails=0
    for s in range(NS):
        n=rng.poisson(t*40); P=np.c_[rng.uniform(-1,3,n),rng.uniform(0,10,n)]
        P=P[~((P[:,0]<0)&(np.hypot(P[:,0],P[:,1])<=1))]          # condition on D_o empty
        X,Y=P[:,0],P[:,1]; left=X<0
        # move 1
        ok=(X>=0)&(Y>=0)&(X<1)&(Y<1); fi=np.floor(H*X[ok]).astype(int); fj=np.floor(H*Y[ok]).astype(int)
        r=rk1[fi,fj]; 
        if len(r)==0 or r.min()>=BIG: fails+=1; continue
        cand=np.where(ok)[0][r==r.min()]; q=cand[np.argmin(Y[cand])]
        hist=[(0.0,0.0,None)]; lab=(int(np.floor(N*X[q])),int(np.floor(N*Y[q]))); hist.append((X[q],Y[q],lab))
        success = (X[q]<1) and (left & (np.hypot(X-X[q],Y-Y[q])<=1)).any()
        m=2
        while not success and m<=MOVES:
            xc,yc,(c,d)=hist[-1]
            ok=(X>=0)&(X<XN/N)&(Y>=yc)&(Y<yc+1)
            I=np.floor(N*X[ok]).astype(int); J=np.floor(N*(Y[ok]-yc)).astype(int)
            rr=rk[m][c,d,I,J]                    # rank in this move's list (BIG if not a candidate)
            if m>=3:
                (a,b)=hist[-2][2]; rp=rk[m-1][a,b]; rc=rp[c,d]
                keep=(b+d+J>=N)&(rp[I,d+J]>rc)&(rp[I,d+J+1]>rc)
                rr=np.where(keep,rr,BIG)
            if len(rr)==0 or rr.min()>=BIG: break
            cand=np.where(ok)[0][rr==rr.min()]; q=cand[np.argmin(Y[cand])]
            lab=(int(np.floor(N*X[q])),int(np.floor(N*(Y[q]-yc)))); hist.append((X[q],Y[q],lab))
            if X[q]<1 and (left&(np.hypot(X-X[q],Y-Y[q])<=1)).any(): success=True
            m+=1
        fails+= not success
    p=fails/NS; print(f"node {node} r={node/32:.4f} t={t:.4f}: simulated W = {p:.5f} +- {np.sqrt(p*(1-p)/NS):.5f}",flush=True)
