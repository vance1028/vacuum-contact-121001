# Use real case pressure loads interpolated across grid levels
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
        sols[n]=(g,k)
    fine=sols[512][0]
    def gerr(n):
        return math.sqrt(sum((interp(sols[n][0],n,i/128)-interp(fine,512,i/128))**2 for i in range(129))/129)
    print('====',case)
    for n in (64,128,256):
        e1,e2=gerr(n),gerr(2*n)
        print(f'n={n}: RMS err={e1:.4e} -> {e2:.4e}, order={math.log(e1/e2)/math.log(2):.3f}, edges {sols[n][1]/n:.4f},{sols[2*n][1]/(2*n):.4f}')
