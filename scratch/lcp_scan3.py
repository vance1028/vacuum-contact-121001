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
case='first'
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
n=len(ref)-1; N=n+1
f=[x['net_force'] for x in pres]
gref=[x['gap'] for x in ref]
L=build_L4(n); A=matmul(L,L)
refedge=max(i for i in range(n) if gref[i]<=1e-9)
rows=[]
for k in range(1,n):
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[f[i]-Ag[i] for i in range(k)]
    ming=min((g[i] for i in idx),default=0)
    minR=min(Rint) if Rint else 0
    eg=max(abs(g[i]-gref[i]) for i in range(N))
    rows.append((abs(minR)+max(0,-ming)*1e9,k,minR,ming,eg))
rows.sort()
for score,k,minR,ming,eg in rows[:8]:
    print(f'k={k} r={k/n:.4f} minR={minR:.5f} ming={ming:.3e} gapErr={eg:.3e}')
print('refedge',refedge, refedge/n)
