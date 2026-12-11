import csv, math
exec(open('/workspace/scratch/final_lcp.py').read().split('def load')[0].split('# constant')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
case='second'
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
n=len(ref)-1; N=n+1
f=[x['net_force'] for x in pres]; gref=[x['gap'] for x in ref]
L=build_L(n); A=matmul(L,L); fscale=max(1.0,abs(max(f,key=abs)))
refedge=max(i for i in range(n) if gref[i]<=1e-9)
print('ref edge',refedge,refedge/n,'fscale',fscale)
# scan k near reference edge
for k in [60,62,64,65,66,67,68,70]:
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[Ag[i]-f[i] for i in range(k)]
    ming=min(g[i] for i in idx)
    print(f'k={k} r={k/n:.4f} minRint={min(Rint):.4f} Rb={Ag[k]-f[k]:.4f} ming={ming:.3e}')
