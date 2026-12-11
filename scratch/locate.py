# locate where the worst curvature error occurs in case 1
import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
ref=num(load('/workspace/cases/first/reference.csv'))
pres=num(load('/workspace/cases/first/pressure.csv'))
n=len(ref)-1; f=[x['net_force'] for x in pres]
g,R,k=solve_contact(n,f); h=1.0/n
kr_ref=[x['radial_curvature'] for x in ref]
errs=[]
for i in range(k+8,n-2):
    kr=(g[i+1]-2*g[i]+g[i-1])/h/h
    errs.append((abs(kr-kr_ref[i]),i,i/n,kr,kr_ref[i]))
errs.sort(reverse=True)
for e in errs[:6]: print(f'i={e[1]} r={e[2]:.4f} ours={e[3]:.4f} ref={e[4]:.4f} abs={e[0]:.4f}')
