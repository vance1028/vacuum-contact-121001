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
    return r,q,[i for i in range(n+1) if g[i]>1e-8]
def lstsq(phi, pts, yfun):
    m=len(phi(0.5))
    A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
    for rr in pts:
        pv=phi(rr); y=yfun(rr)
        for u in range(m):
            b[u]+=y*pv[u]
            for v in range(m): A[u][v]+=pv[u]*pv[v]
    M=[A[u][:]+[b[u]] for u in range(m)]
    for i in range(m):
        p=max(range(i,m),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(m):
            if k!=i:
                f=M[k][i]/M[i][i]
                for j in range(i,m+1): M[k][j]-=f*M[i][j]
    c=[M[i][m]/M[i][i] for i in range(m)]
    return c
for case in ('first','second'):
    r,q,free=recover_q(case)
    n=len(r)-1
    pres=num(load(f'/workspace/cases/{case}/pressure.csv')); ff=[x['net_force'] for x in pres]
    rings=load(f'/workspace/cases/{case}/rings.csv')
    bands=[(float(x['start_radius']),float(x['end_radius'])) for x in rings]
    vm=[(float(x['pressure_low'])+float(x['pressure_high']))/2 for x in rings]
    def bandidx(rr):
        for k,(s,e) in enumerate(bands):
            if s-1e-12<=rr<=e+1e-12: return k
        return -1
    # free-region external samples
    pts=[r[i] for i in range(free[0]+3, free[-1]-3)]
    yfun=lambda rr: q[round(rr*n)]-(vm[bandidx(rr)] if bandidx(rr)>=0 else 0)
    # basis (1-r^2)^k, k=0..K
    for K in (6,10,14,18):
        phi=lambda rr,K=K:[(1-rr**2)**k for k in range(K+1)]
        c=lstsq(phi,pts,yfun)
        pred=lambda rr:sum(c[k]*(1-rr**2)**k for k in range(K+1))
        ferr=max(abs(pred(rr)-yfun(rr)) for rr in pts)
        cpts=[r[i] for i in range(4,free[0]-2)]
        cerr,cr=max((abs(pred(rr)-ff[round(rr*n)]),rr) for rr in cpts)
        scale=max(abs(yfun(rr)) for rr in pts)
        print(f'{case} K={K} freeerr {ferr:.3f} (rel {ferr/scale:.2e}) contacterr {cerr:.4f} at {cr:.3f} pred0={pred(0):.4f} f0={ff[0]:.4f}')
