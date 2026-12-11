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
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
case='first'
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
n=len(ref)-1; N=n+1
f=[x['net_force'] for x in pres]
gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
L=build_L4(n); A=matmul(L,L)
refedge=max(i for i in range(n) if gref[i]<=1e-9)
# start active set = reference contact set
contact=[i<=refedge for i in range(N)]; contact[n]=True
for it in range(300):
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
    rneg=[i for i in ci if R[i]<-1e-8]
    if not gneg and not rneg:
        print('converged it',it); break
    if gneg:
        for i in gneg: contact[i]=True
    if rneg:
        for i in rneg: contact[i]=False
else: print('max iters; final nfree',len(idx))
eg=max(abs(g[i]-gref[i]) for i in range(N))
eR=max(abs(R[i]-Rref[i]) for i in range(N))
edge=max((i for i in range(n) if contact[i]),default=0)
h=1.0/n
def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
print('edge r',edge/n,'gap err',f'{eg:.3e} rel {eg/max(gref):.4f} R err',f'{eR:.3e}')
print('reactions near edge:',[(i,round(R[i],5),Rref[i]) for i in range(edge-2,edge+2)])
print('intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f}')
print('min gap on free',min(g[i] for i in idx))
