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
    # unknowns: c_0..c_D poly in r^2, and v_0..v_2 vacuum
    for D in (4,6,8):
        m=D+1+3
        A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
        # contact samples (skip near center singularity issues, i>=2)
        samples=[]
        for i in range(3, free[0]-1):
            samples.append((r[i]**2, ff[i], -1))
        for i in range(free[0]+3, free[-1]-3):
            samples.append((r[i]**2, q[i], bandidx(i)))
        for x,y,bk in samples:
            row=[x**k for k in range(D+1)]+[1.0 if bk==k else 0.0 for k in range(3)]
            for i in range(m):
                b[i]+=y*row[i]
                for j in range(m): A[i][j]+=row[i]*row[j]
        M=[A[i][:]+[b[i]] for i in range(m)]
        for i in range(m):
            p=max(range(i,m), key=lambda k: abs(M[k][i])); M[i],M[p]=M[p],M[i]
            for k in range(m):
                if k==i: continue
                fct=M[k][i]/M[i][i]
                for j in range(i,m+1): M[k][j]-=fct*M[i][j]
        c=[M[i][m]/M[i][i] for i in range(m)]
        poly=lambda x: sum(c[k]*x**k for k in range(D+1))
        vac=c[D+1:D+4]
        errs=[]
        for x,y,bk in samples:
            pred=poly(x)+(vac[bk] if bk>=0 else 0)
            errs.append(abs(pred-y))
        print(case,'D=',D,'max fit err',f'{max(errs):.4f}','vac=',[f'{v:.3f}' for v in vac], 'poly0=',f'{c[0]:.3f}')
