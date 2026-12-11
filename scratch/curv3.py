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
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    f128=[x['net_force'] for x in pres]
    def f_at(r):
        u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
        return f128[i]*(1-t)+f128[i+1]*t
    n=128; nc=64; h=1.0/n
    gf,_,kf=solve_contact(n,[f_at(i/n) for i in range(n+1)])
    gc,_,_=solve_contact(nc,[f_at(i/nc) for i in range(nc+1)])
    gx=[gf[i]+(gf[i]-interp(gc,nc,i/n))/3.0 for i in range(n+1)]
    kr_ref=[x['radial_curvature'] for x in ref]; kt_ref=[x['circumferential_curvature'] for x in ref]
    lo=kf+6; hi=n-3
    for label,gg in (('raw',gf),('extrap',gx)):
        ekr=0;pkr=1e-300;ekt=0;pkt=1e-300
        for i in range(lo,hi+1):
            kr=(gg[i+1]-2*gg[i]+gg[i-1])/h/h
            kt=(gg[i+1]-gg[i-1])/(2*(i*h)*h)
            pkr=max(pkr,abs(kr_ref[i])); ekr=max(ekr,abs(kr-kr_ref[i]))
            pkt=max(pkt,abs(kt_ref[i])); ekt=max(ekt,abs(kt-kt_ref[i]))
        print(case,label,'2nd curv kr_rel',f'{ekr/pkr:.4f} kt_rel',f'{ekt/pkt:.4f}')
