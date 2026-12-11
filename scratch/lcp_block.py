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
def solve(n,f,maxit=200):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    contact=[False]*(N-1)+[True]
    prev_sets=[]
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
        gneg=set(i for i in idx if g[i]<-1e-9)
        rneg=set(i for i in range(N-1) if contact[i] and R[i]<-1e-8*fscale)
        if not gneg and not rneg:
            return g,R,it+1
        key=(tuple(sorted(gneg)),tuple(sorted(rneg)))
        if key in prev_sets:
            # oscillation: flip only the single worst of each class, prioritizing reaction
            prev_sets=[]
            if rneg:
                j=min(rneg,key=lambda i:R[i]); contact[j]=False
            elif gneg:
                j=min(gneg,key=lambda i:g[i]); contact[j]=True
        else:
            prev_sets.append(key)
            for i in gneg: contact[i]=True
            for i in rneg: contact[i]=False
    raise RuntimeError('no conv')
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it=solve(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    edge=max((i/n for i in range(n) if g[i]<=1e-10),default=0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'iters',it,'edge',f'{edge:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e} resid',f'{rf:.2e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} maxR',f'{max(R[:-1]):.4f} minG',f'{min(g):.2e}')
