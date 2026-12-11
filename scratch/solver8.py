import csv, math
exec(open('/workspace/scratch/solver7.py').read().split('def load')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
case='first'
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
n=len(ref)-1; N=n+1
f=[x['net_force'] for x in pres]
L=build_L(n); A=matmul(L,L)
fscale=max(1.0,max(abs(x) for x in f))
k=-1
for it in range(40):
    idx=list(range(k+1,n))
    g=[0.0]*N
    if idx:
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[0.0]*N
    for i in list(range(0,k+1))+[n]: R[i]=Ag[i]-f[i]
    gneg=[i for i in idx if g[i]<-1e-9]
    rneg=[i for i in range(0,k+1) if R[i]<-1e-8*fscale]
    print(it,'k=',k,'r_edge=',k/n,'min g in free=',(min((g[i] for i in idx),default=0)),'min R in contact=',(min((R[i] for i in range(k+1)),default=0)))
    if not gneg and not rneg: print('CONVERGED'); break
    if gneg: k=max(gneg)
    else: k=min(rneg)-1
# reference edge
gref=[x['gap'] for x in ref]
refedge=max(i for i in range(N) if gref[i]<=1e-9 and i<n)
print('reference contact edge index',refedge,'r=',refedge/n)
