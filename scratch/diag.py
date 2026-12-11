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
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
# diagnostic: solve UNCONSTRAINED plate (all free, pinned edge), examine gap sign and reactions
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref:=load(f'/workspace/cases/{case}/reference.csv'))-1; N=n+1
    f=[x['net_force'] for x in pres]
    L=build_L4(n); A=matmul(L,L)
    idx=list(range(n))
    Aff=[[A[i][j] for j in idx] for i in idx]
    g=solve_dense(Aff,[f[i] for i in idx])+[0.0]
    Ag=matvec(A,g)
    R=[f[i]-Ag[i] for i in range(n)]
    neg=[(i,round(i/n,3),round(g[i],6)) for i in range(n) if g[i]<0]
    print(case,'unconstrained: # negative gap nodes',len(neg),'first few',neg[:5])
    print('  min g',min(g),'at r',g.index(min(g))/n,' max g',max(g))
    # reference edge
    gref=[x['gap'] for x in ref]
    print('  ref contact edge r', max(i/n for i in range(n) if gref[i]<=1e-9))
