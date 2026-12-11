import csv, math
exec(open('/workspace/scratch/radius2.py').read().split('def load')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
# Full feasibility scan including boundary node, with relative tolerance scaled to f magnitude
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    L=build_L(n); A=matmul(L,L)
    fscale=max(1.0,abs(max(f,key=abs)))
    refedge=max(i for i in range(n) if gref[i]<=1e-9)
    print('====',case,'ref edge node',refedge)
    # near reference edge, examine R at ALL contact nodes and free gap
    for k in range(refedge-4,refedge+4):
        g,Ag,Rint,Rb,ming=state(n,A,f,k)
        Rall=Rint+[Rb]
        print(f' k={k} r={k/n:.4f} minRall={min(Rall):.4f} Rb={Rb:.4f} ming={ming:.2e} gerr={max(abs(g[i]-gref[i]) for i in range(n+1)):.3e}')
