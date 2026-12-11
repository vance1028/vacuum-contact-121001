import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    rings=load(f'/workspace/cases/{case}/rings.csv')
    n=len(ref)-1; dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
    def integ(lo,hi,v):
        s=0.0
        for i in range(n):
            if r[i+1]<=lo or r[i]>=hi: continue
            s+=0.5*(r[i]*v[i]+r[i+1]*v[i+1])*dr
        return 2*math.pi*s
    print('====',case)
    Ftot=integ(0,1,f)
    print('total downforce int f =',Ftot)
    # vacuum upforce per band
    for ring in rings:
        s,e=float(ring['start_radius']),float(ring['end_radius'])
        p=(float(ring['pressure_low'])+float(ring['pressure_high']))/2
        area=math.pi*(e*e-s*s)
        print(f"  {ring['ring']}: p_mid={p} area={area:.4f} vac upforce={p*area:.4f}")
    # external total = total + vacuum total
    vt=sum((float(x['pressure_low'])+float(x['pressure_high']))/2*math.pi*(float(x['end_radius'])**2-float(x['start_radius'])**2) for x in rings)
    print('  vacuum total up =',vt,' external down =',Ftot+vt)
    # contact reaction total
    R=[x['reaction'] for x in ref]
    print('  int reaction =',integ(0,1,R))
    # gap-free contact radius and gap at middle/outer ring positions
    for tgt in (0.25,0.46,0.56,0.71,0.78,0.92):
        i=round(tgt*n)
        print(f'  r={tgt}: gap={g[i]:.4e} reaction={R[i]:.4e}')
