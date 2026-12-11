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
L=build_L4(n); A=matmul(L,L)
fscale=max(1.0,abs(max(f,key=abs)))
k=0
for it in range(60):
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[Ag[i]-f[i] for i in range(k+1)]
    gneg=[i for i in idx if g[i]<-1e-9]
    rneg=[i for i in range(k+1) if R[i]<-1e-8*fscale]
    print(it,'k',k,'r',round(k/n,4),'minR',(f'{min(R):.3f}' if R else '-'),'ming',f'{min((g[i] for i in idx),default=0):.3e}','gneg',gneg[:2])
    if not gneg and not rneg: print('CONV'); break
    if gneg: k=max(gneg)
    else: k=max(0,min(rneg)-1)
