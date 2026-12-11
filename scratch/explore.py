import csv, math

def load(path):
    with open(path) as fh:
        return [{k:float(v) for k,v in d.items()} for d in csv.DictReader(fh)]

for case in ('first','second'):
    ref=load(f'/workspace/cases/{case}/reference.csv')
    pres=load(f'/workspace/cases/{case}/pressure.csv')
    n=len(ref)-1
    dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; R=[x['reaction'] for x in ref]
    f=[x['net_force'] for x in pres]
    def integ(v, lo=0.0, hi=1.0):
        s=0.0
        for i in range(n):
            if r[i+1] < lo-1e-15 or r[i] > hi+1e-15: continue
            s+=0.5*(r[i]*v[i]+r[i+1]*v[i+1])*dr
        return 2*math.pi*s
    print('====',case)
    free=[i for i in range(n+1) if g[i]>1e-9]
    print('free radius range:', r[free[0]], '..', r[free[-1]])
    a1=r[free[0]]-dr; a2=r[free[-1]]+dr
    print('int f total =', integ(f))
    print('int f free =', integ(f,a1,a2), ' int f contact=', integ(f)-integ(f,a1,a2))
    print('int R total =', integ(R))
    def L(v,i):
        if i==0:
            return 4*(v[1]-v[0])/dr**2
        return (v[i+1]-2*v[i]+v[i-1])/dr**2 + (v[i+1]-v[i-1])/(2*r[i]*dr)
    Lg=[L(g,i) if 0<i<n else 0.0 for i in range(n+1)]
    L2=[L(Lg,i) if 0<i<n else 0.0 for i in range(n+1)]
    errs=[abs(L2[i]-f[i]) for i in free[2:-2]]
    print('free-zone max |L2 g - f| =', max(errs))
    print('max g*R =', max(g[i]*R[i] for i in range(n+1)))
    contact=[i for i in range(n+1) if i not in free]
    print('contact max |f+R| =', max(abs(f[i]+R[i]) for i in contact))
    print('min R =', min(R), ' min g =', min(g))
    # curvature check: kappa_r = g'', kappa_theta = g'/r
    kr=[0.0]*(n+1); kt=[0.0]*(n+1)
    for i in range(1,n):
        kr[i]=(g[i+1]-2*g[i]+g[i-1])/dr**2
        kt[i]=(g[i+1]-g[i-1])/(2*r[i]*dr)
    kr[0]=kt[0]=4*(g[1]-g[0])/dr**2
    err_kr=max(abs(kr[i]-ref[i]['radial_curvature']) for i in free)
    err_kt=max(abs(kt[i]-ref[i]['circumferential_curvature']) for i in free)
    print('curvature max abs err kr,kt =', err_kr, err_kt)
