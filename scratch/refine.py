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
def solve_contact(n,f,maxit=1000):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,max(abs(x) for x in f))
    contact=[True]*N; contact[n]=True
    for it in range(maxit):
        idx=[i for i in range(N) if not contact[i]]
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        R=[(Ag[i]-f[i]) if contact[i] else 0.0 for i in range(N)]
        gneg=[i for i in idx if g[i]<-1e-9]
        ci=[i for i in range(N-1) if contact[i]]
        rneg=[i for i in ci if R[i]<-1e-8*fscale]
        if not gneg and not rneg: return g,R,it+1
        if gneg:
            for i in gneg: contact[i]=True
        if rneg:
            for i in rneg: contact[i]=False
    raise RuntimeError('no conv')
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

# fine-grid reference load analytic form (discovered): f0+a r^2-r^4
# case first: f0=-0.38950081, a=1.2482 (exact fit). Use f from n=128 csv interpolated to fine grids linearly
ref128=num(load('/workspace/cases/first/reference.csv'))
pres128=num(load('/workspace/cases/first/pressure.csv'))
f128=[x['net_force'] for x in pres128]
gref128=[x['gap'] for x in ref128]
def f_at(r):
    x=max(0.0,min(1.0,r)); u=x*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
sols={}
for n in (64,128,256,512):
    f=[f_at(i/n) for i in range(n+1)]
    g,R,it=solve_contact(n,f)
    sols[n]=(g,R)
    # compare at 128-grid nodes via linear interp
    def interp(gg,r):
        u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
        return gg[i]*(1-t)+gg[i+1]*t
    eg=max(abs(interp(g,i/128)-gref128[i]) for i in range(129))
    peak=max(gref128)
    # concentrated reaction check
    Rmax=max(R[:-1])
    print(f'n={n} iters={it} gap maxerr={eg:.3e} rel={eg/peak:.4f} Rmax={Rmax:.3f} contact_edge_r={max(i/n for i in range(n) if g[i]<=1e-12):.4f}')
# order estimate between consecutive levels using differences on common fine grid (128 nodes)
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
e={}
for n in (64,128,256,512):
    g=sols[n][0]
    e[n]=[interp(g,n,i/128)-gref128[i] for i in range(129)]
for (n1,n2,n3) in [(64,128,256),(128,256,512)]:
    d12=math.sqrt(sum((a-b)**2 for a,b in zip(e[n1],e[n2]))/129)
    d23=math.sqrt(sum((a-b)**2 for a,b in zip(e[n2],e[n3]))/129)
    print(f'levels {n1},{n2},{n3}: observed order ~ {math.log(d12/d23)/math.log(n2/n1):.3f}')
