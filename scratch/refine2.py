import csv, math
src=open('/workspace/scratch/refine.py').read().split('def load')[0]
ns={}; exec(src,ns)
build_L=ns['build_L']; matmul=ns['matmul']; matvec=ns['matvec']; solve_dense=ns['solve_dense']
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
ref128=num(load('/workspace/cases/first/reference.csv'))
pres128=num(load('/workspace/cases/first/pressure.csv'))
f128=[x['net_force'] for x in pres128]; gref128=[x['gap'] for x in ref128]; Rref128=[x['reaction'] for x in ref128]
def f_at(r):
    x=max(0.0,min(1.0,r)); u=x*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
# reference contact edge a ~ 0.793 (between node 101 g=0 and 102 g>0)
for n in (128,256,512,1024):
    f=[f_at(i/n) for i in range(n+1)]
    L=build_L(n); A=matmul(L,L); N=n+1
    k=round(0.793*n)  # boundary node at a
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[0.0]*N
    for i in range(k): R[i]=Ag[i]-f[i]
    Rb=Ag[k]-f[k]
    def interp(gg,r):
        u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
        return gg[i]*(1-t)+gg[i+1]*i*0+gg[i+1]*t
    eg=max(abs(interp(g,i/128)-gref128[i]) for i in range(129))
    print(f'n={n} k={k} interior minR={min(R[:k]):.4f} boundary Rb={Rb:.3f} gap err vs ref={eg:.3e} peak g={max(g):.5f} ref peak={max(gref128):.5f}')
