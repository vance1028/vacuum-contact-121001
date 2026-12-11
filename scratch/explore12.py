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
for case in ('first','second'):
    r,q,free=recover_q(case)
    n=len(r)-1
    rings=load(f'/workspace/cases/{case}/rings.csv')
    bands=[(float(x['start_radius']),float(x['end_radius'])) for x in rings]
    def bandidx(rr):
        for k,(s,e) in enumerate(bands):
            if s-1e-12 <= rr <= e+1e-12: return k
        return -1
    # fit f0 + a r^2 - r^4 + vacuum constants on free region
    m=5
    A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
    pts=range(free[0]+3, free[-1]-3)
    for i in pts:
        x=r[i]**2; y=q[i]; bk=bandidx(r[i])
        row=[1,x,-x*x]+[1.0 if bk==k else 0.0 for k in range(3)]
        for u in range(m):
            b[u]+=y*row[u]
            for v in range(m): A[u][v]+=row[u]*row[v]
    M=[A[u][:]+[b[u]] for u in range(m)]
    for i in range(m):
        p=max(range(i,m), key=lambda k: abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(m):
            if k==i: continue
            f=M[k][i]/M[i][i]
            for j in range(i,m+1): M[k][j]-=f*M[i][j]
    c=[M[i][m]/M[i][i] for i in range(m)]
    f0,a=c[0],c[1]; vac=c[2:5]
    errs=[]
    for i in pts:
        bk=bandidx(r[i])
        pred=f0+a*r[i]**2-r[i]**4+(vac[bk] if bk>=0 else 0)
        errs.append(abs(pred-q[i]))
    print(case,'f0=',f'{f0:.6f}','a=',f'{a:.6f}','vac=',[f'{v:.4f}' for v in vac],'max free err',f'{max(errs):.4f}')
    # compare f0 with pressure.csv center value
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    print('  pressure center =', pres[0]['net_force'])
