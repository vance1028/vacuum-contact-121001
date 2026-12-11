import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
case='second'
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
f128=[x['net_force'] for x in pres]
def f_at(r):
    u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
for n in (64,128,256,512):
    f=[f_at(i/n) for i in range(n+1)]
    g,R,k=solve_contact(n,f)
    print(f'n={n} edge r={k/n:.4f} peak gap={max(g):.5f}')
# fine solution structure
f=[f_at(i/512) for i in range(513)]
g,R,k=solve_contact(512,f)
print('fine grid: contact nodes',k+1,'free first gap',g[k+1] if k+1<512 else '-')
