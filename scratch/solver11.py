import csv, math
exec(open('/workspace/scratch/solver7.py').read().split('def load')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

def solve(n,f,maxit=500):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,max(abs(x) for x in f))
    # interior contact nodes C=[0..k-1] (g=0, reaction>=0); boundary node k: g=0 but full eq, carries reaction
    # free nodes [k+1..n-1]; node n clamped g=0
    k=0  # boundary node at 0 initially (no interior contact)
    for it in range(maxit):
        interior=list(range(0,k))
        free_eq=list(range(k,n))  # nodes with full equations; g_k pinned 0
        # equations: full rows for free_eq, g=0 rows for interior
        # unknowns: g on free_eq, with g_k=0 -> solve on k+1..n-1
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in interior: R[i]=Ag[i]-f[i]
        R[k]=Ag[k]-f[k]  # concentrated boundary reaction
        gneg=[i for i in idx if g[i]<-1e-9]
        rneg=[i for i in range(0,k+1) if R[i]<-1e-8*fscale]
        if not gneg and not rneg:
            return g,R,it+1,k
        if gneg:
            k=max(gneg)  # new boundary node; nodes up to k-1 interior contact
        else:
            j=min(rneg)
            if j==k: k=max(0,k-1)  # boundary reaction negative: move boundary out
            else: k=j  # interior negative: release through j (j becomes boundary)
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
    print(case,'iters',it,'boundary node',k,'r=',k/n,'gap err',f'{eg:.3e}','R err',f'{eR:.3e}','free resid',f'{rf:.2e}','comp',f'{max(g[i]*R[i] for i in range(n+1)):.2e}')
    # reaction integral vs reference
    h=1.0/n
    def integ(v):
        return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    print('  int R ours',f'{integ(R):.6f}','ref',f'{integ(Rref):.6f}')
