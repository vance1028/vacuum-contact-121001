import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
def solve_dense(A,b):
    n=len(A)
    if n==0: return []
    M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        piv=M[i][i]
        for k in range(n):
            if k==i: continue
            fc=M[k][i]/piv
            for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]
def solve_active(n,f,maxit=500,verbose=False):
    L=build_L4(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    contact=[True]*(N-1)+[True]  # all nodes contact incl pinned n
    for it in range(maxit):
        idx=[i for i in range(N-1) if not contact[i]]
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in range(N-1):
            if contact[i]: R[i]=f[i]-Ag[i]
        gneg=[i for i in idx if g[i]<-1e-9]
        ci=[i for i in range(N-1) if contact[i]]
        rneg=[i for i in ci if R[i]<-1e-8*fscale]
        if verbose and it<10: print(it,'nfree',len(idx),'gneg',len(gneg),'rneg',len(rneg),'minR',min((R[i] for i in ci),default=0))
        if not gneg and not rneg:
            return g,R,it+1
        # single worst flip each, contact additions first
        if gneg:
            j=min(gneg,key=lambda i:g[i]); contact[j]=True
        else:
            j=min(rneg,key=lambda i:R[i]); contact[j]=False
    raise RuntimeError('no convergence')
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it=solve_active(n,f,verbose=(case=='first'))
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-12]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    edge=max((i/n for i in range(n) if g[i]<=1e-10),default=0)
    print(case,'iters',it,'edge r',f'{edge:.4f} gap err',f'{eg:.3e} rel {eg/max(gref):.4f} R err',f'{eR:.3e} resid',f'{rf:.2e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f}')
