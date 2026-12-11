import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    n=len(ref)-1
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; ff=[x['net_force'] for x in pres]
    a=max(r[i] for i in range(n+1) if g[i]<=1e-9 and r[i]<0.99)
    print('====',case,'contact edge ~',a)
    # sample f in contact region
    for i in range(0,round(a*n)+1,8):
        print(f'  r={r[i]:.3f} f={ff[i]:.5f}')
