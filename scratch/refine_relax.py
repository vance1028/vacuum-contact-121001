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
def solve_relaxed(n,f,eps):
    L=build_L4(n); A=matmul(L,L); m=n
    g=[0.0]*m
    Ab=[[A[i][j] for j in range(m)] for i in range(m)]
    beta=1.0/eps
    for outer in range(400):
        active=[i for i in range(m) if g[i]<=0.0]
        M=[row[:] for row in Ab]
        for i in active: M[i][i]+=beta
        gn=solve_dense(M,[f[i] for i in range(m)])
        d=max(abs(gn[i]-g[i]) for i in range(m)); g=gn
        if d<1e-13: break
    return g+[0.0],outer+1
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
pres128=num(load('/workspace/cases/first/pressure.csv'))
ref128=num(load('/workspace/cases/first/reference.csv'))
f128=[x['net_force'] for x in pres128]; gref=[x['gap'] for x in ref128]
def f_at(r):
    u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
prev=None
for n in (64,128,256,512):
    f=[f_at(i/n) for i in range(n+1)]
    eps=(1.0/n)**4   # 4th-order consistent regularization
    g,it=solve_relaxed(n,f,eps)
    eg=max(abs(interp(g,n,i/128)-gref[i]) for i in range(129))
    edge=max((i/n for i in range(n) if g[i]<=1e-9),default=0)
    print(f'n={n} it={it} eps={eps:.1e} gapErr={eg:.3e} rel={eg/max(gref):.4f} edge={edge:.4f}')
