import math
exec(open('/workspace/scratch/radius2.py').read().split('def load')[0])
# Manufactured axisymmetric contact problem with KNOWN smooth solution:
# choose gap g(r) = 0 for r<=a ; g(r) = C (r-a)^4 for r>a (C2 smooth at a, matches obstacle)
# clamped at r=1: g(1)=C(1-a)^4 !=0 -> modify: g=C(r-a)^4 * (1-r)^2 style to clamp
# Use g(r)= C * max(0,r-a)^4 * B(r) with B(r) chosen so g'(1)=0,g(1)=0: B=(1-r)^2 won't give simple LCP f.
# Simpler: define g, compute f=L2 g, obstacle 0, and verify solver reproduces g for various n.
a=0.6; C=1.0
def gex(r):
    d=max(0.0,r-a)
    return C*d**4 * (1-r)**2
# f via the same discrete operator at fine grid (self-consistent), then check solver on coarse grids
def f_from_g(n):
    L=build_L(n); A=matmul(L,L); N=n+1
    g=[gex(i/n) for i in range(N)]
    return matvec(A,g), g
# active-set solver with general sets and oscillation guard
def solve_as(n,f,maxit=500):
    L=build_L(n); A=matmul(L,L); N=n+1
    contact=[True]*(N-1)+[True]
    seen=set()
    for it in range(maxit):
        idx=[i for i in range(N-1) if not contact[i]]
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in range(N-1):
            if contact[i]: R[i]=f[i]-Ag[i]
        gneg=[i for i in idx if g[i]<-1e-10]
        rneg=[i for i in range(N-1) if contact[i] and R[i]<-1e-9]
        if not gneg and not rneg: return g,R,it
        key=(tuple(gneg),tuple(rneg))
        if key in seen:
            seen.clear()
            if rneg: contact[min(rneg,key=lambda i:R[i])]=False
            else: contact[min(gneg,key=lambda i:g[i])]=True
        else:
            seen.add(key)
            for i in gneg: contact[i]=True
            for i in rneg: contact[i]=False
    raise RuntimeError('no conv')
for n in (64,128,256):
    f,gtrue=f_from_g(n)
    g,R,it=solve_as(n,f)
    err=max(abs(g[i]-gtrue[i]) for i in range(n+1))
    edge=max((i/n for i in range(n) if g[i]<=1e-12),default=0)
    print(f'n={n} iters={it} gapErr={err:.3e} edge={edge:.4f} (true a={a}) maxR={max(R[:-1]):.3f}')
