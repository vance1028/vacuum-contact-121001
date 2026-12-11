import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    n=len(ref)-1
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; ff=[x['net_force'] for x in pres]
    a=max(r[i] for i in range(n+1) if g[i]<=1e-9 and r[i]<0.99)
    ie=round(a*n)-1
    # fit poly in r^2 degree 3 on contact region
    D=3; m=D+1
    A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
    pts=[i for i in range(2,ie+1)]
    for i in pts:
        x=r[i]**2; y=ff[i]
        pv=[x**k for k in range(m)]
        for u in range(m):
            b[u]+=y*pv[u]
            for v in range(m): A[u][v]+=pv[u]*pv[v]
    M=[A[u][:]+[b[u]] for u in range(m)]
    for i in range(m):
        p=max(range(i,m), key=lambda k: abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(m):
            if k==i: continue
            f=M[k][i]/M[i][i]
            for j in range(i,m+1): M[k][j]-=f*M[i][j]
    c=[M[i][m]/M[i][i] for i in range(m)]
    errs=[abs(sum(c[k]*r[i]**(2*k) for k in range(m))-ff[i]) for i in pts]
    print(case,'contact poly deg3 coeffs',[f'{x:.6g}' for x in c],'maxerr',f'{max(errs):.2e}')
    # check (1-r^2)^2 form
    # print f/(1-r^2)^2
    print('  f/(1-r^2)^2 sample:', [f'{ff[i]/(1-r[i]**2)**2:.6g}' for i in pts[::12]])
