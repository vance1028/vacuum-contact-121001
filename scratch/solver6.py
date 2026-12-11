import csv, math, sys
sys.setrecursionlimit(10000)
exec(open('/workspace/scratch/solver5.py').read().split('def load')[0])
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
contact=[True]*N
def state(contact):
    idx=[i for i in range(N) if not contact[i]]
    g=[0.0]*N
    if idx:
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[(f[i]-Ag[i]) if contact[i] else 0.0 for i in range(N)]
    return g,R,idx
for it in range(60):
    g,R,idx=state(contact)
    g_viol=[i for i in idx if g[i]<-1e-9]
    ci=[i for i in range(N-1) if contact[i]]
    r_viol=[i for i in ci if R[i]<-1e-7*fscale]
    nfree=len(idx)
    if it<12 or it%10==0:
        print(it,'nfree',nfree,'gviol',g_viol[:3],'rviol',[(i,round(R[i],1)) for i in r_viol[:3]])
    if not g_viol and not r_viol:
        print('converged at',it); break
    if r_viol:
        j=min(r_viol,key=lambda i:R[i]); contact[j]=False
    elif g_viol:
        j=max(g_viol,key=lambda i:g[i]); contact[j]=True
