# Hybrid: 2nd-order determines contact edge k; 4th-order operator re-solves free region
# with g=0 on 0..k (wide stencil reaches into zero-contact nodes safely since g=0 there).
import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; f=[x['net_force'] for x in pres]
    g2,R,k=solve_contact(n,f)
    # 4th order re-solve free nodes k+1..n-1 with g=0 on contact
    L4=build_L4(n); A4=matmul(L4,L4); N=n+1
    idx=list(range(k+1,n))
    Aff=[[A4[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    g4=[0.0]*N
    for t,i in enumerate(idx): g4[i]=sub[t]
    gref=[x['gap'] for x in ref]
    lo,hi=k+12,n-6
    e4=max(abs(g4[i]-gref[i]) for i in range(lo,hi+1))
    e2=max(abs(g2[i]-gref[i]) for i in range(lo,hi+1))
    pk=max(gref[i] for i in range(lo,hi+1))
    print(case,'2nd rel',f'{e2/pk:.4f}','4th hybrid rel',f'{e4/pk:.4f}')
