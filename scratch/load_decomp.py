import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
# Strategy: external load f_ext(r)=c0+c1 r^2-r^4 (quartic, exact in contact region),
# vacuum = constant per ring band (only where sealed). Fit c0,c1 from contact-region f (=f_ext there).
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    rings=load(f'/workspace/cases/{case}/rings.csv')
    n=len(ref)-1
    f=[x['net_force'] for x in pres]; g=[x['gap'] for x in ref]
    contact=[i for i in range(n+1) if g[i]<=1e-9 and i<n]
    # least squares fit c0+c1 r^2-r^4 = f  => c0+c1 r^2 = f+r^4
    sx=sy=sxx=sxy=0.0
    for i in contact[1:]:
        x=(i/n)**2; y=f[i]+(i/n)**4
        sx+=x; sy+=y; sxx+=x*x; sxy+=x*y
    m=len(contact)-1
    det=m*sxx-sx*sx
    c1=(m*sxy-sx*sy)/det; c0=(sy-c1*sx)/m
    pred=[c0+c1*(i/n)**2-(i/n)**4 for i in range(n+1)]
    cerr=max(abs(pred[i]-f[i]) for i in contact)
    print(case,'quartic external: c0',f'{c0:.6f} c1',f'{c1:.6f} contact fit err',f'{cerr:.2e}')
    # vacuum residual in free ring bands
    bands=[(x['ring'],float(x['start_radius']),float(x['end_radius'])) for x in rings]
    for name,s,e in bands:
        idx=[i for i in range(n+1) if s-1e-12<=i/n<=e+1e-12 and g[i]>1e-9]
        if idx:
            vac=[f[i]-pred[i] for i in idx]
            print(f'  {name} band free: vacuum mean={sum(vac)/len(vac):.3f} min={min(vac):.3f} max={max(vac):.3f}')
        else:
            print(f'  {name} band: fully in contact (vacuum unobservable, use record)')
