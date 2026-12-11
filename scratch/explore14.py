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
# natural cubic spline
def spline(xs,ys):
    n=len(xs)-1; h=[xs[i+1]-xs[i] for i in range(n)]
    A=[[0.0]*(n+1) for _ in range(n+1)]; b=[0.0]*(n+1)
    A[0][0]=1; A[n][n]=1
    for i in range(1,n):
        A[i][i-1]=h[i-1]; A[i][i]=2*(h[i-1]+h[i]); A[i][i+1]=h[i]
        b[i]=3*((ys[i+1]-ys[i])/h[i]-(ys[i]-ys[i-1])/h[i-1])
    for i in range(n+1):
        p=max(range(i,n+1),key=lambda k:abs(A[k][i])); A[i],A[p]=A[p],A[i]; b[i],b[p]=b[p],b[i]
        for k in range(n+1):
            if k!=i:
                f=A[k][i]/A[i][i]
                for j in range(i,n+1): A[k][j]-=f*A[i][j]
                b[k]-=f*b[i]
    z=[b[i]/A[i][i] for i in range(n+1)]
    def ev(x):
        i=min(max(0,next((k for k in range(n) if xs[k]<=x<=xs[k+1]),n-1)),n-1)
        t=(x-xs[i])/h[i]
        return t*ys[i+1]+(1-t)*ys[i]+h[i]**2*((t**3-t)*z[i+1]+((1-t)**3-(1-t))*z[i])/3
    return ev
for case in ('first','second'):
    r,q,free=recover_q(case)
    n=len(r)-1
    pres=num(load(f'/workspace/cases/{case}/pressure.csv')); ff=[x['net_force'] for x in pres]
    # vacuum levels from ring midpoints (reference nominal)
    rings=load(f'/workspace/cases/{case}/rings.csv')
    bands=[(float(x['start_radius']),float(x['end_radius'])) for x in rings]
    vm=[(float(x['pressure_low'])+float(x['pressure_high']))/2 for x in rings]
    def bandidx(rr):
        for k,(s,e) in enumerate(bands):
            if s-1e-12 <= rr <= e+1e-12: return k
        return -1
    # smooth external = q - vacuum in free bands
    xs=[]; ys=[]
    for i in range(free[0]+3, free[-1]-3):
        bk=bandidx(r[i])
        xs.append(r[i]); ys.append(q[i]-(vm[bk] if bk>=0 else 0))
    ev=spline(xs,ys)
    # check free region reconstruction of f
    ferr=max(abs(ev(r[i])+(vm[bandidx(r[i])] if bandidx(r[i])>=0 else 0)-ff[i]) for i in range(free[0]+1,free[-1]-1))
    # compare extrapolated external at contact region vs f (which equals external there)
    cerr=max((abs(ev(r[i])-ff[i]),r[i]) for i in range(4,free[0]-2))
    print(case,'free reconstruction maxerr',f'{ferr:.4f}','| contact extrap maxerr',f'{cerr[0]:.4f} at r={cerr[1]:.3f}')
    print('  spline value at contact edge r=%.3f: %.5f vs f=%.5f'%(r[free[0]-1],ev(r[free[0]-1]),ff[free[0]-1]))
    print('  spline at r=0:',f'{ev(0):.5f} vs f(0)=',ff[0])
    # relative error
    scale=max(abs(ff[i]) for i in range(n+1))
    print('  relative contact err:', f'{cerr[0]/scale:.5f}')
