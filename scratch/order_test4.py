import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    f128=[x['net_force'] for x in pres]
    def f_at(r):
        u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
        return f128[i]*(1-t)+f128[i+1]*t
    sols={}
    for n in (64,128,256,512):
        f=[f_at(i/n) for i in range(n+1)]
        g,R,k=solve_contact(n,f)
        sols[n]=g
    fine=sols[512]
    def gerr(n):
        return max(abs(interp(sols[n],n,i/512)-fine[i]) for i in range(513))
    print('====',case)
    for n in (64,128,256):
        e1,e2=gerr(n),gerr(2*n)
        print(f'n={n}: maxerr={e1:.4e} -> {e2:.4e}, order={math.log(e1/e2)/math.log(2):.3f}')
