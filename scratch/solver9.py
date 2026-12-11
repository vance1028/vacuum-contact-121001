import csv, math
exec(open('/workspace/scratch/solver7.py').read().split('def load')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

def solve(n,f,maxit=500):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,max(abs(x) for x in f))
    k=-1
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in range(0,k+1): R[i]=Ag[i]-f[i]
        R[n]=Ag[n]-f[n]  # clamped edge boundary shear (can have either sign)
        gneg=[i for i in idx if g[i]<-1e-9]
        rneg=[i for i in range(0,k+1) if R[i]<-1e-8*fscale]
        if not gneg and not rneg: return g,R,it+1,k
        if gneg: k=max(gneg)
        else: k=min(rneg)-1
    raise RuntimeError('no convergence')

for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it,k=solve(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    free_idx=[i for i in range(n+1) if g[i]>1e-12]
    rf=max((abs(Ag[i]-f[i]) for i in free_idx),default=0.0)
    # reaction residual in contact
    rc=max((abs(Ag[i]-f[i]-R[i]) for i in range(k+1)),default=0.0)
    print(case,'iters',it,'edge r=',k/n,'gap err',f'{eg:.3e}','R err',f'{eR:.3e}','free resid',f'{rf:.2e}','comp',f'{max(g[i]*R[i] for i in range(n+1)):.2e}')
