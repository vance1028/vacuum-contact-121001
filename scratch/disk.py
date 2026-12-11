import math
exec(open('/workspace/scratch/radius2.py').read().split('def load')[0])
a=0.6
def gex(r):
    d=max(0.0,r-a)
    return d**4*(1-r)**2
def solve_disk(n,f,maxit=200):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    # contact [0..k], free k+1..n-1. node k pinned; its reaction not checked (boundary)
    k=0
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        # interior contact reactions 0..k-1 (2nd-order stencil boundary only touches k,k+1)
        Rint=[f[i]-Ag[i] for i in range(k)]
        ming=min((g[i] for i in idx),default=0.0)
        rneg=[i for i in range(k) if Rint[i]<-1e-9*fscale]
        gneg=[i for i in idx if g[i]<-1e-10]
        if not rneg and not gneg:
            R=[0.0]*N
            for i in range(k): R[i]=f[i]-Ag[i]
            R[k]=f[k]-Ag[k]
            return g,R,it,k
        if gneg:
            k=max(gneg)         # expand contact to innermost penetration
        else:
            k=min(rneg)-1 if rneg else k  # shrink contact
    raise RuntimeError('no conv')
for n in (64,128,256,512):
    L=build_L(n); A=matmul(L,L); N=n+1
    gtrue=[gex(i/n) for i in range(N)]
    f=matvec(A,gtrue)
    g,R,it,k=solve_disk(n,f)
    err=max(abs(g[i]-gtrue[i]) for i in range(N))
    print(f'manu n={n} it={it} k={k} edge={k/n:.4f} true {a} err={err:.3e}')
