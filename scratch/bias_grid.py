import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
pres=num(load('/workspace/cases/first/pressure.csv'))
ref=num(load('/workspace/cases/first/reference.csv'))
f128=[x['net_force'] for x in pres]; gref128=[x['gap'] for x in ref]
def f_at(r):
    u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
for n in (128,256,512):
    g,R,k=solve_contact(n,[f_at(i/n) for i in range(n+1)])
    # compare at reference deep nodes r in [0.9,0.95]
    ratios=[]
    for j in range(116,122):
        r=j/128
        ratios.append(interp(g,n,r)/gref128[j])
    print(f'n={n} edge r={k/n:.4f} mean ratio={sum(ratios)/len(ratios):.4f}')
