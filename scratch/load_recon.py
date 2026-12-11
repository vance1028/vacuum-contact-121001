import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def solve_dense_sys(A,b):
    n=len(A); M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(n):
            if k==i: continue
            fc=M[k][i]/M[i][i]
            for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]
# Reconstruction: f_ext(r) = quartic (exact in contact) + correction phi(r) that vanishes in contact.
# phi represented as spline on free-region nodes, zero in contact. Vacuum band constants derived from records.
# For load scenarios: rebuild f = scale*f_ext + sum p_k * indicator(sealed band k).
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    rings=load(f'/workspace/cases/{case}/rings.csv')
    seal=load(f'/workspace/cases/{case}/seal_observations.csv')
    n=len(ref)-1
    f=[x['net_force'] for x in pres]; g=[x['gap'] for x in ref]
    contact_edge=max(i for i in range(n) if g[i]<=1e-9)
    # quartic external from deep contact (skip 2 nodes near edge for cleanliness)
    pts=list(range(2,contact_edge-2))
    sx=sy=sxx=sxy=m0=0.0
    for i in pts:
        x=(i/n)**2; y=f[i]+(i/n)**4
        sx+=x; sy+=y; sxx+=x*x; sxy+=x*y; m0+=1
    det=m0*sxx-sx*sx
    c1=(m0*sxy-sx*sy)/det; c0=(sy-c1*sx)/m0
    fq=[c0+c1*(i/n)**2-(i/n)**4 for i in range(n+1)]
    # residual in contact should be zero
    cerr=max(abs(fq[i]-f[i]) for i in range(2,contact_edge-2))
    # band vacuum from seal record midpoints
    band_p={}
    for row in seal:
        band_p[row['ring']]=(float(row['lower_valid_pressure'])+float(row['upper_valid_pressure']))/2
    print(case,'quartic contact err',f'{cerr:.2e} band pressures',band_p)
    # external in free region: f_ext = f - vacuum(record) on sealed bands that are free
    bands={x['ring']:(float(x['start_radius']),float(x['end_radius'])) for x in rings}
    def band_at(rr):
        for nm,(s,e) in bands.items():
            if s-1e-12<=rr<=e+1e-12: return nm
        return None
    # check: does f - fq - vacuum vanish in free bands? (validates additive decomposition)
    for nm in bands:
        s,e=bands[nm]
        idx=[i for i in range(n+1) if s<=i/n<=e and g[i]>1e-9]
        if idx:
            resid=[f[i]-fq[i]-band_p[nm] for i in idx]
            print(f'  {nm}: free-band residual mean {sum(resid)/len(resid):.3f} range [{min(resid):.2f},{max(resid):.2f}]')
