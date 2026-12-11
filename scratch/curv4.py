import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    f=[x['net_force'] for x in pres]; n=len(ref)-1
    g,R,k=solve_contact(n,f); h=1.0/n
    kr_ref=[x['radial_curvature'] for x in ref]; kt_ref=[x['circumferential_curvature'] for x in ref]
    # scan how error decreases with decidable region start offset
    for off in (6,10,14,18,24):
        lo=k+off; hi=n-3
        ekr=0;pkr=1e-300;ekt=0;pkt=1e-300
        for i in range(lo,hi+1):
            kr=(g[i+1]-2*g[i]+g[i-1])/h/h
            kt=(g[i+1]-g[i-1])/(2*(i*h)*h)
            pkr=max(pkr,abs(kr_ref[i])); ekr=max(ekr,abs(kr-kr_ref[i]))
            pkt=max(pkt,abs(kt_ref[i])); ekt=max(ekt,abs(kt-kt_ref[i]))
        print(case,'offset',off,'kr_rel',f'{ekr/pkr:.4f} kt_rel',f'{ekt/pkt:.4f}')
