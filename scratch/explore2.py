import csv, math
def load(path):
    with open(path) as fh:
        return [{k:float(v) for k,v in d.items()} for d in csv.DictReader(fh)]
case='first'
ref=load(f'/workspace/cases/{case}/reference.csv'); pres=load(f'/workspace/cases/{case}/pressure.csv')
n=len(ref)-1; dr=1.0/n
r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]; f=[x['net_force'] for x in pres]
# 4th order central first/second derivatives
def d1(v,i):
    return (v[i-2]-8*v[i-1]+8*v[i+1]-v[i+2])/(12*dr)
def d2(v,i):
    return (-v[i-2]+16*v[i-1]-30*v[i]+16*v[i+1]-v[i+2])/(12*dr**2)
# L v = v'' + v'/r
def L(v,i):
    if i<2 or i>n-2: return None
    return d2(v,i)+d1(v,i)/r[i]
Lg=[L(g,i) for i in range(n+1)]
L2=[None]*(n+1)
for i in range(4,n-3):
    li=Lg
    # L of Lg at i needs Lg at i±2,i±1
    d2L=(-li[i-2]+16*li[i-1]-30*li[i]+16*li[i+1]-li[i+2])/(12*dr**2)
    d1L=(li[i-2]-8*li[i-1]+8*li[i+1]-li[i+2])/(12*dr)
    L2[i]=d2L+d1L/r[i]
errs=[abs(L2[i]-f[i]) for i in range(6,n-5) if g[i]>1e-9]
print('4th order free-zone max err:', max(errs), 'rel:', max(errs)/max(abs(x) for x in f))
# curvature via 4th order vs reference
errs_kr=[]; errs_kt=[]
for i in range(3,n-2):
    if g[i]>1e-9:
        kr=d2(g,i); kt=d1(g,i)/r[i]
        errs_kr.append(abs(kr-ref[i]['radial_curvature']))
        errs_kt.append(abs(kt-ref[i]['circumferential_curvature']))
print('curv 4th err kr:', max(errs_kr), 'kt:', max(errs_kt))
# 2nd order curvature check restricted away from boundary
errs_kr2=[]
for i in range(3,n-2):
    if g[i]>1e-9:
        kr=(g[i+1]-2*g[i]+g[i-1])/dr**2
        errs_kr2.append((abs(kr-ref[i]['radial_curvature']), i, r[i]))
print('2nd order kr max err:', max(errs_kr2))
# maybe reference curvature = -g''? check sign at a point
i=20
print('at r=',r[i],'g=',g[i],'ref kr=',ref[i]['radial_curvature'],'g\" 2nd=',(g[i+1]-2*g[i]+g[i-1])/dr**2)
