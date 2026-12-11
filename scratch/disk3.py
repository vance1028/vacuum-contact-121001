# Physical test: constant downward load f=-q0 on clamped plate; contact disk forms at center.
# Verify: (1) solver converges monotonically, (2) grid refinement shows convergence order
import math
exec(open('/workspace/scratch/disk.py').read().split('def solve_disk')[0])
def solve_disk(n,f,maxit=300):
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
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
sols={}
for n in (64,128,256,512):
    f=[-1.0]*(n+1)
    g,R,it,k=solve_disk(n,f)
    sols[n]=g
    print(f'n={n} iters={it} contact edge r={k/n:.4f} peak gap={max(g):.6f} min gap={min(g):.2e} min interior R={min(R[:max(1,k)]):.4f}')
# order: compare coarse vs fine at 64-grid nodes, successive differences
for (n1,n2,n3) in [(64,128,256),(128,256,512)]:
    d12=math.sqrt(sum((interp(sols[n1],n1,i/64)-interp(sols[n2],n2,i/64))**2 for i in range(65))/65)
    d23=math.sqrt(sum((interp(sols[n2],n2,i/64)-interp(sols[n3],n3,i/64))**2 for i in range(65))/65)
    print(f'levels {n1},{n2},{n3}: order ~ {math.log(d12/d23)/math.log(n2/n1):.3f}')
