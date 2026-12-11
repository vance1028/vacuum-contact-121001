import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; N=n+1
    gref=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,gref)
    free=[i for i in range(N) if gref[i]>1e-9]
    inner=list(range(free[0]+4,free[-1]-3))
    r4=max(abs(Ag[i]-f[i]) for i in inner)
    scale=max(abs(f[i]) for i in inner)
    # 2nd order comparison
    h=1.0/n
    L2=[[0.0]*N for _ in range(N)]
    L2[0][0]=-4/h**2; L2[0][1]=4/h**2
    L2[n][n]=-2/h**2; L2[n][n-1]=(1/h**2-1/(2*h))+(1/h**2+1/(2*h))
    for i in range(1,n):
        ri=i*h
        L2[i][i-1]=1/h**2-1/(2*ri*h); L2[i][i]=-2/h**2; L2[i][i+1]=1/h**2+1/(2*ri*h)
    A2=matmul(L2,L2); Ag2=matvec(A2,gref)
    r2=max(abs(Ag2[i]-f[i]) for i in inner)
    print(case,'4th rel',f'{r4/scale:.2e}','2nd rel',f'{r2/scale:.2e}')
