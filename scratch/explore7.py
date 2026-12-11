import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def recover_q(case):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    n=len(ref)-1; dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]
    def d1(v,i): return (v[i-2]-8*v[i-1]+8*v[i+1]-v[i+2])/(12*dr)
    def d2(v,i): return (-v[i-2]+16*v[i-1]-30*v[i]+16*v[i+1]-v[i+2])/(12*dr**2)
    def L(v,i): return d2(v,i)+d1(v,i)/r[i]
    Lg=[0.0]*(n+1)
    for i in range(2,n-1): Lg[i]=L(g,i)
    q=[0.0]*(n+1)
    for i in range(4,n-3):
        q[i]=((-Lg[i-2]+16*Lg[i-1]-30*Lg[i]+16*Lg[i+1]-Lg[i+2])/(12*dr**2)
              +(Lg[i-2]-8*Lg[i-1]+8*Lg[i+1]-Lg[i+2])/(12*dr)/r[i])
    free=[i for i in range(n+1) if g[i]>1e-8]
    return r,q,free
def fit(case, basis):
    r,q,free=recover_q(case)
    lo,hi=free[0]+3, free[-1]-3
    m=len(basis)
    def phi(k,x):
        if basis=='t': # chebyshev-like in x mapped [0,1] -> t in [-1,1]
            return math.cos(k*math.acos(2*x-1))
        if basis=='u': # (1-x)^k
            return (1-x)**k
    X=[r[i]**2 for i in range(lo,hi)]; Y=[q[i] for i in range(lo,hi)]
    A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
    for x,y in zip(X,Y):
        pv=[phi(k,x) for k in range(m)]
        for i in range(m):
            b[i]+=y*pv[i]
            for j in range(m): A[i][j]+=pv[i]*pv[j]
    M=[A[i][:]+[b[i]] for i in range(m)]
    for i in range(m):
        p=max(range(i,m), key=lambda k: abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(m):
            if k==i: continue
            f=M[k][i]/M[i][i]
            for j in range(i,m+1): M[k][j]-=f*M[i][j]
    c=[M[i][m]/M[i][i] for i in range(m)]
    pred=lambda x: sum(c[k]*phi(k,x) for k in range(m))
    err=max(abs(pred(x)-y) for x,y in zip(X,Y))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv')); ff=[x['net_force'] for x in pres]
    cerr=max((abs(pred(r[i]**2)-ff[i]), r[i]) for i in range(5,lo-2))
    print(case,basis,'m=',m,'free fit err',f'{err:.4f}','| contact extrap err',f'{cerr[0]:.4f} at r={cerr[1]:.3f}')
    return c,pred
for case in ('first','second'):
    for basis in ('t','u'):
        for m in (8,12,16):
            fit(case,basis) if basis=='t' or m==12 else None
