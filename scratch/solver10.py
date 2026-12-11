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
k=101
idx=list(range(k+1,n))
g=[0.0]*N
Aff=[[A[i][j] for j in idx] for i in idx]
sub=solve_dense(Aff,[f[i] for i in idx])
for t,i in enumerate(idx): g[i]=sub[t]
Ag=matvec(A,g)
print('node, r, g_ours, g_ref, R_ours(Ag-f), R_ref')
for i in list(range(96,106))+[110,120,128]:
    print(i, round(i/n,4), f'{g[i]:.3e}', f'{gref[i]:.3e}', f'{Ag[i]-f[i]:.4f}', f'{Rref[i]:.4f}')
# check free eq residual on free nodes
print('free resid max', max(abs(Ag[i]-f[i]) for i in idx))
# check g>=0 on free
print('min g free', min(g[i] for i in idx))
