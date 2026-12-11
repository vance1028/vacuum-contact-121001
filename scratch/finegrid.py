# Solve on finer grids (256,512) by interpolating load, compare curvature against 128 reference.
import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
case='first'
pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
f128=[x['net_force'] for x in pres]
def f_at(r):
    u=max(0.0,min(1.0,r))*128; i=min(127,int(u)); t=u-i
    return f128[i]*(1-t)+f128[i+1]*t
kr_ref=[x['radial_curvature'] for x in ref]; kt_ref=[x['circumferential_curvature'] for x in ref]
for n in (128,256,512):
    f=[f_at(i/n) for i in range(n+1)]
    g,R,k=solve_contact(n,f); h=1.0/n
    # compare on reference 128 nodes in deep free region (r>0.86)
    ekr=0;pkr=1e-300;ekt=0;pkt=1e-300
    for j in range(112,125):
        r=j/128
        u=r*n; i=min(n-1,int(u)); t=u-i
        kr=(interp(g,n,(i+1)/n)-2*interp(g,n,i/n)+interp(g,n,(i-1)/n))/h/h if False else 0
        # use node-based second difference then interp curvature
        ii=min(n-2,max(1,int(r*n)))
        kr=(g[ii+1]-2*g[ii]+g[ii-1])/h/h
        kt=(g[ii+1]-g[ii-1])/(2*(ii*h)*h)
        pkr=max(pkr,abs(kr_ref[j])); ekr=max(ekr,abs(kr-kr_ref[j]))
        pkt=max(pkt,abs(kt_ref[j])); ekt=max(ekt,abs(kt-kt_ref[j]))
    print(f'n={n} k={k} kr_rel={ekr/pkr:.4f} kt_rel={ekt/pkt:.4f}')
