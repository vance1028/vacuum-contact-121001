import csv, math
exec(open('/workspace/scratch/order_test.py').read().split('# use case-first')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
ref=num(load('/workspace/cases/first/reference.csv'))
pres=num(load('/workspace/cases/first/pressure.csv'))
n=len(ref)-1; f=[x['net_force'] for x in pres]
g,R,k=solve_contact(n,f)
gref=[x['gap'] for x in ref]
errs=[]
for i in range(k+8,n-5):
    errs.append((abs(g[i]-gref[i])/max(gref[i],1e-12),i,i/n,g[i],gref[i]))
errs.sort(reverse=True)
for e in errs[:6]: print(f'r={e[2]:.4f} rel={e[0]:.4f} ours={e[3]:.6f} ref={e[4]:.6f}')
# absolute error scale vs peak
peak=max(gref[i] for i in range(k+8,n-5))
abs_e=max(abs(g[i]-gref[i]) for i in range(k+8,n-5))
print('deep peak',peak,'abs err',abs_e,'rel',abs_e/peak)
