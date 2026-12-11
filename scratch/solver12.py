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
gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
L=build_L(n); A=matmul(L,L)
fscale=max(1.0,max(abs(x) for x in f))
# try each candidate boundary k; interior contact 0..k-1, node k free-eq pinned g=0, free k+1..n-1
for k in [98,99,100,101,102,103,104]:
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[Ag[i]-f[i] for i in range(k)]
    Rb=Ag[k]-f[k]
    ming=min((g[i] for i in idx),default=0)
    minR=min(Rint) if Rint else 0
    print(f'k={k} r={k/n:.4f} minR_interior={minR:.4f} R_boundary={Rb:.4f} min g free={ming:.3e} gerr={max(abs(g[i]-gref[i]) for i in range(N)):.3e}')
