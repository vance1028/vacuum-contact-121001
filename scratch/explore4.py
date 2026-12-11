import csv, math
def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
case='second'
ref=num(load(f'/workspace/cases/{case}/reference.csv'))
n=len(ref)-1; dr=1.0/n
r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]
def d1(v,i): return (v[i-2]-8*v[i-1]+8*v[i+1]-v[i+2])/(12*dr)
def d2(v,i): return (-v[i-2]+16*v[i-1]-30*v[i]+16*v[i+1]-v[i+2])/(12*dr**2)
def L(v,i): return d2(v,i)+d1(v,i)/r[i]
# q_e = L2 g at each interior point (need two L applications)
Lg=[0.0]*(n+1)
for i in range(2,n-1): Lg[i]=L(g,i)
q=[0.0]*(n+1)
for i in range(4,n-3):
    d2L=(-Lg[i-2]+16*Lg[i-1]-30*Lg[i]+16*Lg[i+1]-Lg[i+2])/(12*dr**2)
    d1L=(Lg[i-2]-8*Lg[i-1]+8*Lg[i+1]-Lg[i+2])/(12*dr)
    q[i]=d2L+d1L/r[i]
# print q across free region at coarse samples
for i in range(66,127,4):
    print(f"r={r[i]:.4f} gap={g[i]:.4e} q_e(=L2g)={q[i]:.2f}")
# look for sharp steps in q at ring edges 0.5625(i=72),0.7109(91),0.78125(100),0.9219(118)
for i in [71,72,73,90,91,92,99,100,101,117,118,119]:
    print(f"r={r[i]:.4f} q={q[i]:.3f} qdiff={q[i]-q[i-1]:.3f}")
