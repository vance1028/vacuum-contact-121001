import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
# manufactured test: g=(1-r^2)^2 * (1 + 0.5 r^2), clamp satisfied; compute f=L2 g on fine grid via same operator and check solve accuracy
def gex(r): return (1-r*r)**2*(1+0.5*r*r)
def solve_dense(A,b):
    n=len(A); M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(n):
            if k==i: continue
            fc=M[k][i]/M[i][i]
            for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]
for n in (32,64,128,256):
    L=build_L4(n); A=matmul(L,L); N=n+1
    g=[gex(i/n) for i in range(N)]
    f=matvec(A,g)
    # solve with g_n=0
    idx=list(range(n))
    Aff=[[A[i][j] for j in idx] for i in idx]
    gh=solve_dense(Aff,[f[i] for i in idx])+[0.0]
    err=max(abs(gh[i]-g[i]) for i in range(N))
    print('n=',n,'BVP self-consistency err',f'{err:.2e}')
# check against reference deep free region
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    gref=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,gref)
    free=[i for i in range(N) if gref[i]>1e-9]
    inner=range(free[0]+4,free[-1]-3)
    r4=max(abs(Ag[i]-f[i]) for i in inner)
    scale=max(abs(f[i]) for i in inner)
    print(case,'4th order deep free abs',f'{r4:.4f} rel',f'{r4/scale:.2e}')
