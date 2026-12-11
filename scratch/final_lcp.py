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
def solve_contact(n,f,maxit=300):
    # LCP: g>=0, R=Ag-f >=0, g'R=0. Contact disk 0..k contiguous; boundary node carries eqn.
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    k=0
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[Ag[i]-f[i] for i in range(k)]      # correct upward reaction
        Rb=Ag[k]-f[k]
        ming=min((g[i] for i in idx),default=0.0)
        rneg=[i for i in range(k) if Rint[i]<-1e-9*fscale]
        gneg=[i for i in idx if g[i]<-1e-10]
        if not rneg and not gneg:
            R=[0.0]*N
            for i in range(k): R[i]=Ag[i]-f[i]
            R[k]=Rb
            return g,R,it,k
        if gneg: k=max(gneg)
        elif rneg: k=min(rneg)-1
    raise RuntimeError('no conv')
# constant load test with order
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
sols={}
for n in (64,128,256,512):
    f=[-1.0]*(n+1)
    g,R,it,k=solve_contact(n,f)
    sols[n]=g
    print(f'const-load n={n} it={it} edge r={k/n:.4f} peak={max(g):.6f} minR={min(R[:max(1,k)]):.4f} Rb={R[k]:.3f}')
for (n1,n2,n3) in [(64,128,256),(128,256,512)]:
    d12=math.sqrt(sum((interp(sols[n1],n1,i/64)-interp(sols[n2],n2,i/64))**2 for i in range(65))/65)
    d23=math.sqrt(sum((interp(sols[n2],n2,i/64)-interp(sols[n3],n3,i/64))**2 for i in range(65))/65)
    print(f'  order {n1}/{n2}/{n3}: {math.log(d12/d23)/math.log(n2/n1):.3f}')

def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it,k=solve_contact(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'it',it,'edge r',f'{k/n:.4f} (ref {max(i/n for i in range(n) if gref[i]<=1e-9):.4f}) gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e} Rb',f'{R[k]:.4f}')
