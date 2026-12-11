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

def solve_pgs(n,f,iters=200000):
    L=build_L(n); A=matmul(L,L); N=n+1
    # scale: penalty formulation g>=0. Use projected Gauss-Seidel on A g - f = R, with g=max(0,...)
    g=[0.0]*N; g[n]=0.0
    diag=[A[i][i] for i in range(N)]
    for it in range(iters):
        maxchange=0.0
        for i in range(N-1):  # node n fixed
            s=f[i]-sum(A[i][j]*g[j] for j in range(N) if j!=i)
            gnew=max(0.0,s/diag[i])
            maxchange=max(maxchange,abs(gnew-g[i])); g[i]=gnew
        if maxchange<1e-13: break
    Ag=matvec(A,g)
    R=[max(0.0,f[i]-Ag[i]) if i<N-1 else f[i]-Ag[i] for i in range(N)]
    return g,R,it+1

def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it=solve_pgs(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    free_idx=[i for i in range(n+1) if g[i]>1e-12]
    rf=max((abs(Ag[i]-f[i]) for i in free_idx),default=0.0)
    print(case,'PGS iters',it,'max gap err',f'{eg:.3e}','R err',f'{eR:.3e}','resid',f'{rf:.2e}','nfree',len(free_idx))
