import csv, math
def build_L(n):
    h=1.0/n; N=n+1
    L=[[0.0]*N for _ in range(N)]
    L[0][0]=-4/h**2; L[0][1]=4/h**2
    L[n][n]=-2/h**2
    L[n][n-1]=(1/h**2 - 1/(2*h))+(1/h**2 + 1/(2*h))
    for i in range(1,n):
        ri=i*h
        L[i][i-1]=1/h**2 - 1/(2*ri*h)
        L[i][i]=-2/h**2
        L[i][i+1]=1/h**2 + 1/(2*ri*h)
    return L
def matmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]
def matvec(A,v): return [sum(A[i][j]*v[j] for j in range(len(v))) for i in range(len(A))]
def psor(n,f,omega=1.5,iters=200000,tol=1e-11):
    L=build_L(n); A=matmul(L,L); m=n
    g=[0.0]*m
    diag=[A[i][i] for i in range(m)]
    fscale=max(1.0,abs(max(f,key=abs)))
    for it in range(iters):
        maxdiff=0.0
        for i in range(m):
            s=f[i]-sum(A[i][j]*g[j] for j in range(m) if j!=i)
            gnew=max(0.0, omega*s/diag[i]+(1-omega)*g[i])
            maxdiff=max(maxdiff,abs(gnew-g[i])); g[i]=gnew
        if maxdiff<tol*max(1.0,max(abs(x) for x in g)): break
    gfull=g+[0.0]; Ag=matvec(A,gfull)
    R=[0.0]*(n+1)
    for i in range(m):
        r=f[i]-Ag[i]; R[i]=r if r>0 else 0.0
    return gfull,R,it+1
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
import time
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    t0=time.time()
    g,R,it=psor(n,f,omega=1.7,iters=30000)
    dt=time.time()-t0
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    edge=max((i/n for i in range(n) if g[i]<=1e-10),default=0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'it',it,f'{dt:.1f}s edge',f'{edge:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e} resid',f'{rf:.2e} intR',f'{integ(R):.5f} ref',f'{integ(Rref):.5f}')
