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
    pres=num(load(f'/workspace/cases/{case}/pressure.csv')); ff=[x['net_force'] for x in pres]
    rings=load(f'/workspace/cases/{case}/rings.csv')
    bands=[(float(x['start_radius']),float(x['end_radius'])) for x in rings]
    def bandidx(i):
        for k,(s,e) in enumerate(bands):
            if s-1e-12 <= r[i] <= e+1e-12: return k
        return -1
    D=8; m=D+1+3
    # scale x by 1/4 (r/2)^(2k) for conditioning; build normal equations with ridge
    S=0.25
    A=[[0.0]*m for _ in range(m)]; b=[0.0]*m; nsamp=0
    samples=[]
    for i in range(3, free[0]-1): samples.append((r[i], ff[i], -1))
    for i in range(free[0]+3, free[-1]-3): samples.append((r[i], q[i], bandidx(i)))
    for rr,y,bk in samples:
        x=rr*rr*S
        row=[x**k for k in range(D+1)]+[1.0 if bk==k else 0.0 for k in range(3)]
        nsamp+=1
        for i in range(m):
            b[i]+=y*row[i]
            for j in range(m): A[i][j]+=row[i]*row[j]
    # tiny ridge
    for i in range(m): A[i][i]+=1e-10*A[0][0]
    M=[A[i][:]+[b[i]] for i in range(m)]
    for i in range(m):
        p=max(range(i,m), key=lambda k: abs(M[k][i])); M[i],M[p]=M[p],M[i]
        piv=M[i][i]
        for k in range(m):
            if k==i: continue
            fct=M[k][i]/piv
            for j in range(i,m+1): M[k][j]-=fct*M[i][j]
    c=[M[i][m]/M[i][i] for i in range(m)]
    vac=c[D+1:D+4]
    poly=lambda rr: sum(c[k]*(rr*rr*S)**k for k in range(D+1))
    errs=[]
    for rr,y,bk in samples:
        pred=poly(rr)+(vac[bk] if bk>=0 else 0)
        errs.append(abs(pred-y))
    # contact-only and free-only
    ce=[abs(poly(rr)-y) for rr,y,bk in samples if bk<0]
    print(case,'nsamp',nsamp,'max err',f'{max(errs):.4f} contact max {max(ce):.4f}')
    print('  vacuum est:', [f'{v:.4f}' for v in vac])
    # also compute residuals within each free band
    for k in range(3):
        be=[abs(poly(rr)+vac[k]-y) for rr,y,bk in samples if bk==k]
        if be: print(f'  band {k} max residual {max(be):.4f} n={len(be)}')
