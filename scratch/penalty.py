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

def solve_penalty(n,f,beta=None,g0=None):
    L=build_L4(n); A=matmul(L,L); N=n+1
    if beta is None:
        # scale beta to problem: diagonal of A ~ (n)^4; choose beta ~ 1e3 * typical |f| scale
        beta=1e6
    # unknowns 0..n-1 (node n pinned). Penalize negative g: regularized LCP via Fischer? Use quadratic obstacle:
    # min 1/2 g' A g - f'g + beta/2 sum [min(g,0)]^2  -> A g + beta min(g,0) 1 = f (sign: g<0 penalty)
    # Solve by fixed-point/Newton: residual A g - f + beta min(g,0)=0
    g=[0.0]*n
    Afree=[[A[i][j] for j in range(n)] for i in range(n)]
    for outer in range(200):
        # Newton with active set of currently-penalized nodes
        pen=[i for i in range(n) if g[i]<0]
        M=[row[:] for row in Afree]
        for i in pen: M[i][i]+=beta
        b=[f[i]-beta*0 for i in range(n)]
        # for free (non-pen) rows: A g = f; pen rows: (A+beta I)g=f
        gn=solve_dense(M,b)
        diff=max(abs(gn[i]-g[i]) for i in range(n))
        g=gn
        if diff<1e-12: break
    gfull=g+[0.0]
    Ag=matvec(A,gfull)
    R=[max(0.0,Ag[i]-f[i]) for i in range(N)]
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
    for beta in (1e4,1e6,1e8):
        g,R,it=solve_penalty(n,f,beta)
        eg=max(abs(g[i]-gref[i]) for i in range(n+1))
        eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
        edge=max((i/n for i in range(n) if g[i]<=1e-10),default=0)
        print(case,'beta',beta,'iters',it,'gap err',f'{eg:.3e} rel {eg/max(gref):.4f} R err',f'{eR:.3e} edge',f'{edge:.3f} min g {min(g):.2e}')
