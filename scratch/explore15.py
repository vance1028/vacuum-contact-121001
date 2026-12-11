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
    vm=[(float(x['pressure_low'])+float(x['pressure_high']))/2 for x in rings]
    def bandidx(rr):
        for k,(s,e) in enumerate(bands):
            if s-1e-12 <= rr <= e+1e-12: return k
        return -1
    # check q vs f within free region
    dmax=max(abs(q[i]-ff[i]) for i in range(free[0]+3,free[-1]-3))
    print(case,'q vs f free max diff:',dmax)
    # external = q - vacuum; print values near free-region inner edge
    for i in range(free[0], free[0]+10):
        bk=bandidx(r[i])
        ext=q[i]-(vm[bk] if bk>=0 else 0)
        print(f'  r={r[i]:.4f} q={q[i]:.3f} bk={bk} ext={ext:.3f} f={ff[i]:.3f}')
