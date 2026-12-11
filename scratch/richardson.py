# Richardson extrapolation: fine (n) and coarse (n/2) second-order solutions.
# g_exact ≈ g_fine + (g_fine - g_coarse_interp)/(2^p - 1), p=2 for gap.
# Then 4th-order curvature on extrapolated field. Validate vs reference.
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
    n=128; nc=64
    gf,_,kf=solve_contact(n,[f_at(i/n) for i in range(n+1)])
    gc,_,kc=solve_contact(nc,[f_at(i/nc) for i in range(nc+1)])
    # extrapolated gap on fine grid
    gx=[0.0]*(n+1)
    for i in range(n+1):
        r=i/n
        gx[i]=gf[i]+(gf[i]-interp(gc,nc,r))/3.0
    gref=[x['gap'] for x in ref]; kr_ref=[x['radial_curvature'] for x in ref]
    h=1.0/n
    lo=kf+6; hi=n-3
    # gap errors
    eg_raw=max(abs(gf[i]-gref[i]) for i in range(lo,hi+1))
    eg_x=max(abs(gx[i]-gref[i]) for i in range(lo,hi+1))
    pk=max(gref[i] for i in range(lo,hi+1))
    # curvature 4th order on extrapolated field
    ekr=0; pkr=1e-300
    for i in range(lo+2,hi-1):
        kr=(-gx[i-2]+16*gx[i-1]-30*gx[i]+16*gx[i+1]-gx[i+2])/(12*h*h)
        pkr=max(pkr,abs(kr_ref[i])); ekr=max(ekr,abs(kr-kr_ref[i]))
    ekr_raw=0
    for i in range(lo+2,hi-1):
        kr=(-gf[i-2]+16*gf[i-1]-30*gf[i]+16*gf[i+1]-gf[i+2])/(12*h*h)
        ekr_raw=max(ekr_raw,abs(kr-kr_ref[i]))
    print(case,'gap rel raw',f'{eg_raw/pk:.4f} extrap',f'{eg_x/pk:.4f}')
    print('   kr rel raw',f'{ekr_raw/pkr:.4f} extrap',f'{ekr/pkr:.4f}')
