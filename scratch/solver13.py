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
# Replicate reference solution structure: contact 0..101, free 102..127, node 128 pinned
# Solve free eqns; compute R = Ag-f on contact region
k=101
idx=list(range(k+1,n))
g=[0.0]*N
Aff=[[A[i][j] for j in idx] for i in idx]
sub=solve_dense(Aff,[f[i] for i in idx])
for t,i in enumerate(idx): g[i]=sub[t]
Ag=matvec(A,g)
R=[max(0.0,Ag[i]-f[i]) if i<=k else 0.0 for i in range(N)]
h=1.0/n
def integ(v):
    return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
print('contact 0..101: gap err', max(abs(g[i]-gref[i]) for i in range(N)))
print('R ours interior samples vs ref:')
for i in (0,50,99,100,101):
    print(' ',i, f'{R[i]:.5f}', f'{Rref[i]:.5f}')
# what does reference do at node 101: ref gap=0, ref reaction=0. Check Ag-f there
print('Ag-f at 101:',Ag[101]-f[101])
# so reference has g=0,R=0 at boundary but Ag!=f -> neither eqn nor reaction? Check ref near 101-102
for i in (100,101,102,103):
    print('node',i,'gref',gref[i],'Rref',Rref[i],'Ag-f',Ag[i]-f[i],'f',f[i])
# integral balance: total down force
print('int f:',integ(f),' int Rref:',integ(Rref),' int Rours:',integ(R))
