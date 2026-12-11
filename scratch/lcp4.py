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

def solve_contact4(n,f,maxit=300):
    L=build_L4(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,max(abs(x) for x in f))
    # contact disk 0..k, free k+1..n-1, node n clamped. Node k pinned g=0 but full equation (boundary reaction)
    k=0
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in range(k+1): R[i]=Ag[i]-f[i]
        gneg=[i for i in idx if g[i]<-1e-9]
        rneg=[i for i in range(k+1) if R[i]<-1e-8*fscale]
        if not gneg and not rneg:
            return g,R,it+1,k
        if gneg:
            k=max(gneg)
        else:
            j=min(rneg)
            k=max(0,j-1)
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
    g,R,it,k=solve_contact4(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,g)
    free_idx=[i for i in range(n+1) if g[i]>1e-12]
    rf=max((abs(Ag[i]-f[i]) for i in free_idx),default=0.0)
    rc=max((abs(Ag[i]-f[i]-R[i]) for i in range(k+1)),default=0.0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    print(case,'iters',it,'edge r=',k/n,'gap err',f'{eg:.3e} (rel {eg/max(gref):.3f})','R err',f'{eR:.3e}')
    print('   free resid',f'{rf:.2e} contact resid',f'{rc:.2e} comp',f'{max(g[i]*R[i] for i in range(n+1)):.2e}')
    print('   int R ours',f'{integ(R):.6f} ref',f'{integ(Rref):.6f}')
