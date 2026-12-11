import csv, math

def build_L(n):
    h=1.0/n
    N=n+1
    L=[[0.0]*N for _ in range(N)]
    for i in range(N):
        if i==0:
            L[0][0]=-4/h**2; L[0][1]=4/h**2
        elif i==n:
            L[n][n]=-2/h**2
            L[n][n-1]=(1/h**2 - 1/(2*h))+(1/h**2 + 1/(2*h))  # ghost n+1 = n-1
        else:
            ri=i*h
            L[i][i-1]=1/h**2 - 1/(2*ri*h)
            L[i][i]=-2/h**2
            L[i][i+1]=1/h**2 + 1/(2*ri*h)
    return L

def matmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]

def matvec(A,v): return [sum(A[i][j]*v[j] for j in range(len(v))) for i in range(len(A))]

def solve_dense(A,b):
    n=len(A); M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        piv=M[i][i]
        for k in range(n):
            if k==i: continue
            f=M[k][i]/piv
            for j in range(i,n+1): M[k][j]-=f*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]

def solve_contact(n,f,tol=1e-9,maxit=300):
    L=build_L(n); A=matmul(L,L); N=n+1
    contact=[True]*N
    fscale=max(1.0,max(abs(x) for x in f))
    for it in range(maxit):
        free=[not c for c in contact]
        g=[0.0]*N
        idx=[i for i in range(N) if free[i]]
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            gsub=solve_dense(Aff,[f[i] for i in idx])
            for k,i in enumerate(idx): g[i]=gsub[k]
        Ag=matvec(A,g)
        R=[0.0]*N
        for i in range(N):
            if contact[i]: R[i]=f[i]-Ag[i]
        vg=min((g[i] for i in idx),default=0.0)
        ci=[i for i in range(N) if contact[i]]
        vR=min((R[i] for i in ci),default=0.0)
        if vg>=-tol and vR>=-tol*fscale: break
        if vg<0 and idx:
            j=idx[min(range(len(idx)),key=lambda k:g[idx[k]])]; contact[j]=True
        if vR<0 and ci:
            j=ci[min(range(len(ci)),key=lambda k:R[ci[k]])]; contact[j]=False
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
    g,R,it=solve_contact(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    print(case,'iters',it,'max gap err',f'{eg:.3e}','max reaction err',f'{eR:.3e}')
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    rf=max(abs(Ag[i]-f[i]) for i in range(n+1) if g[i]>1e-12)
    print('  free eq residual',f'{rf:.3e}','complementarity',f'{max(abs(g[i]*R[i]) for i in range(n+1)):.3e}')
