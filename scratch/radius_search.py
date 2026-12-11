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
def solve(n,f,margin=3):
    L=build_L4(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    lo,hi=1,n-2  # bisection on boundary node k
    def state(k):
        idx=list(range(k+1,n))
        g=[0.0]*N
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        # interior nodes (away from wide-stencil boundary): reactions only meaningful at i <= k-margin
        interior=list(range(max(1,k-margin+1)))
        R=[f[i]-Ag[i] for i in interior]
        ming=min((g[i] for i in idx),default=0)
        return g,Ag,R,ming
    # feasibility: interior R>=0 AND free g>=0. R decreases as k grows (more contact), g on free stays >=? 
    # find largest k with interior minR >= 0, then check g>=0
    best=None
    for k in range(1,n-1):
        g,Ag,R,ming=state(k)
        minR=min(R) if R else 0
        if minR>=-1e-7*fscale and ming>=-1e-9:
            best=k; break
    if best is None:
        # fallback: minimize total violation
        cands=[]
        for k in range(1,n-1):
            g,Ag,R,ming=state(k)
            minR=min(R) if R else 0
            cands.append((max(0,-minR)/fscale+max(0,-ming)*1e8,k))
        cands.sort(); best=cands[0][1]
    g,Ag,R,ming=state(best)
    Rfull=[0.0]*N
    for i in range(best): Rfull[i]=f[i]-Ag[i]
    Rfull[best]=f[best]-Ag[best]
    return g,Rfull,best
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,k=solve(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'k',k,'r',f'{k/n:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e} resid',f'{rf:.2e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e} refedge', max(i/n for i in range(n) if gref[i]<=1e-9))
