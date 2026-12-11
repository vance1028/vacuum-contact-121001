import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
def solve_dense(A,b):
    n=len(A)
    M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        piv=M[i][i]
        for k in range(n):
            if k==i: continue
            fc=M[k][i]/piv
            for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]

def solve_relaxed(n,f,eps=None):
    # regularized complementarity: R = max(0, f-Ag) replaced by smooth max; solve via fixed point
    # equation on free unknowns 0..n-1: A g - f + phi_eps(g)=0 where phi_eps = max(0,-g/eps)*? 
    # use penalty-iteration continuation on eps
    L=build_L4(n); A=matmul(L,L); N=n+1; m=n
    if eps is None: eps=1e-7
    g=[0.0]*m
    Ab=[[A[i][j] for j in range(m)] for i in range(m)]
    for outer in range(300):
        # active penalty nodes where g small/negative: solve (A + beta I on active) g = f
        beta=1.0/eps
        active=[i for i in range(m) if g[i]<=0.0]
        M=[row[:] for row in Ab]
        for i in active: M[i][i]+=beta
        gn=solve_dense(M,[f[i] for i in range(m)])
        d=max(abs(gn[i]-g[i]) for i in range(m))
        g=gn
        if d<1e-13: break
    gfull=g+[0.0]
    Ag=matvec(A,gfull)
    R=[0.0]*N
    for i in range(m):
        r=f[i]-Ag[i]
        R[i]=r if r>0 else 0.0
    return gfull,R,outer+1
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    print('====',case)
    for eps in (1e-5,1e-7,1e-9):
        g,R,it=solve_relaxed(n,f,eps)
        eg=max(abs(g[i]-gref[i]) for i in range(n+1))
        eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
        edge=max((i/n for i in range(n) if g[i]<=1e-9),default=0)
        print(f' eps={eps:.0e} iters={it} gapErr={eg:.3e} rel={eg/max(gref):.4f} Rerr={eR:.3e} edge={edge:.3f} minG={min(g):.2e}')
