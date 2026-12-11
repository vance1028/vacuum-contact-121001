import csv, math
def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv')); pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
    def integ(lo,hi):
        s=0.0
        for i in range(n):
            x0,x1=r[i],r[i+1]
            if x1<=lo or x0>=hi: continue
            s+=0.5*(x0*f[i]+x1*f[i+1])*dr
        return 2*math.pi*s
    print('====',case)
    for (lo,hi,name) in [(0.78,0.92,'outer band'),(0.56,0.71,'middle band'),(0.25,0.46,'inner band'),(0.7969,1.0,'outer free region')]:
        print(f'  int f {name} [{lo},{hi}] = {integ(lo,hi):.3f}')
    # band areas
    for p,lo,hi in [('outer',0.78,0.92),('middle',0.56,0.71),('inner',0.25,0.46)]:
        area=math.pi*(hi*hi-lo*lo)
        print(f'  {p} band area={area:.4f}')
