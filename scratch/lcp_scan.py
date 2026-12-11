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
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; N=n+1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    L=build_L4(n); A=matmul(L,L)
    fscale=max(1.0,abs(max(f,key=abs)))
    print('====',case)
    # scan boundary k over plausible range; interior contact 0..k-1, node k pinned with full eqn
    refedge=max(i for i in range(n) if gref[i]<=1e-9)
    for k in range(max(1,refedge-6),refedge+6):
        idx=list(range(k+1,n))
        g=[0.0]*N
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[Ag[i]-f[i] for i in range(k)]
        Rb=Ag[k]-f[k]
        ming=min((g[i] for i in idx),default=0)
        ok=ming>=-1e-9 and (not Rint or min(Rint)>=-1e-7*fscale)
        if k in range(refedge-3,refedge+3):
            print(f'k={k} r={k/n:.4f} minRint={min(Rint) if Rint else 0:.4f} Rb={Rb:.3f} ming={ming:.2e} feasible={ok}')
