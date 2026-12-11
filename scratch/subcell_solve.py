# Does adjusting the discrete contact edge to the subcell radius remove the 4% gap bias?
# Compare solver gap field vs reference, quantifying bias vs random error.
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
# ratio ours/ref in stable deep region
ratios=[g[i]/gref[i] for i in range(k+12,n-5) if gref[i]>1e-6]
print('mean ratio',sum(ratios)/len(ratios),'min',min(ratios),'max',max(ratios))
# If nearly constant bias, correcting contact edge won't change free-region shape much.
# Check RMS vs max, and whether error correlates with proximity to edge.
for i in range(k+12,n-5,4):
    print(f'r={i/n:.3f} ratio={g[i]/gref[i]:.4f}')
