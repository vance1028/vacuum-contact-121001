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
    refedge=max(i for i in range(n) if gref[i]<=1e-9)
    best=None
    for k in range(1,n):
        idx=list(range(k+1,n))
        g=[0.0]*N
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[f[i]-Ag[i] for i in range(k)]   # correct sign
        ming=min((g[i] for i in idx),default=0)
        minR=min(Rint) if Rint else 0
        feasible=ming>=-1e-9 and minR>=-1e-7*fscale
        if feasible:
            eg=max(abs(g[i]-gref[i]) for i in range(N))
            if best is None or eg<best[1]: best=(k,eg,minR,ming)
    print('best feasible k=',best[0],'r=',best[0]/n,'gap err',f'{best[1]:.3e}','ref edge r=',refedge/n,'minR',f'{best[2]:.4f}')
    # detailed at best
    k=best[0]
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[0.0]*N
    for i in range(k): R[i]=f[i]-Ag[i]
    R[k]=f[k]-Ag[k]
    eR=max(abs(R[i]-Rref[i]) for i in range(N))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    print('  R max err',f'{eR:.3e} intR ours',f'{integ(R):.6f} ref',f'{integ(Rref):.6f}')
    print('  Rb at boundary node',f'{R[k]:.4f} ref R there',f'{Rref[k]:.5f}')
