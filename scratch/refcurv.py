import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    n=len(ref)-1; h=1.0/n
    g=[x['gap'] for x in ref]; kr_ref=[x['radial_curvature'] for x in ref]
    free=[i for i in range(n+1) if g[i]>1e-9]
    # 4th order curvature on REFERENCE gap
    err=0; peak=1e-300
    for i in range(free[0]+3,free[-1]-2):
        kr=(-g[i-2]+16*g[i-1]-30*g[i]+16*g[i+1]-g[i+2])/(12*h*h)
        peak=max(peak,abs(kr_ref[i])); err=max(err,abs(kr-kr_ref[i]))
    # 2nd order
    err2=0
    for i in range(free[0]+1,free[-1]-1):
        kr2=(g[i+1]-2*g[i]+g[i-1])/h*h/h/h
        err2=max(err2,abs(kr2-kr_ref[i]))
    print(case,'4th-order kr rel on reference field:',err/peak)
