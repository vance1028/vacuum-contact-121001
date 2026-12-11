import csv, math
def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv')); pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    rings=load(f'/workspace/cases/{case}/rings.csv')
    n=len(ref)-1; dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
    print('====',case)
    free=[i for i in range(n+1) if g[i]>1e-9]
    jumps=[]
    for i in range(free[0]+1, free[-1]):
        d=f[i]-f[i-1]
        if abs(d)>1.0: jumps.append((round(r[i],5), round(d,3)))
    print('jumps in free region:', jumps)
    for ring in rings:
        s,e=float(ring['start_radius']),float(ring['end_radius'])
        i_s=round(s/dr); i_e=round(e/dr)
        print(f"  ring {ring['ring']}: band {s}-{e}, f edges: {f[i_s]:.2f},{f[i_e]:.2f}, gap: {g[i_s]:.1e},{g[i_e]:.1e}, p_mid={(float(ring['pressure_low'])+float(ring['pressure_high']))/2}")
