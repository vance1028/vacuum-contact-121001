import math
exec(open('/workspace/scratch/disk.py').read().split('def solve_disk')[0])
# Build a problem whose exact solution has contact disk r<=a:
# choose gap g(r)=0 for r<=a, g=C (r-a)^3 (1-r)^2 for r>a -> C1 smooth? (r-a)^3 gives g,g' continuous, g'' jumps (ok for obstacle)
a=0.55; C=2.0
def gex(r):
    if r<=a: return 0.0
    d=r-a
    return C*d**3*(1-r)**2
def solve_disk(n,f,maxit=200):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    k=0
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[f[i]-Ag[i] for i in range(k)]
        ming=min((g[i] for i in idx),default=0.0)
        rneg=[i for i in range(k) if Rint[i]<-1e-9*fscale]
        gneg=[i for i in idx if g[i]<-1e-10]
        if not rneg and not gneg:
            R=[0.0]*N
            for i in range(k): R[i]=f[i]-Ag[i]
            R[k]=f[k]-Ag[k]
            return g,R,it,k
        if gneg: k=max(gneg)
        elif rneg: k=min(rneg)-1
    raise RuntimeError('no conv')
prev=None
for n in (64,128,256,512):
    L=build_L(n); A=matmul(L,L); N=n+1
    gtrue=[gex(i/n) for i in range(N)]
    f=matvec(A,gtrue)
    g,R,it,k=solve_disk(n,f)
    err=max(abs(g[i]-gtrue[i]) for i in range(N))
    # interior reaction should be >=0 and match f (since Ag=0 in contact: R=f-Ag, g=0 -> Ag from stencil)
    print(f'n={n} it={it} edge={k/n:.4f} true {a} gapErr={err:.3e} minR={min(R[:max(1,k)]):.4f} Rb={R[k]:.4f}')
