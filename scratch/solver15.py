import csv, math, importlib.util
spec=importlib.util.spec_from_file_location('s14','/workspace/scratch/solver14.py')
# solver14 runs at import; instead redefine minimal pieces by reading until 'for case'
src=open('/workspace/scratch/solver14.py').read().split('for case')[0]
ns={}
exec(src,ns)
build_L4=ns['build_L4']; build_L=ns['build_L']; matmul=ns['matmul']; matvec=ns['matvec']
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; N=n+1
    f=[x['net_force'] for x in pres]; gref=[x['gap'] for x in ref]
    L4=build_L4(n); A4=matmul(L4,L4); Ag4=matvec(A4,gref)
    L2=build_L(n); A2=matmul(L2,L2); Ag2=matvec(A2,gref)
    free=[i for i in range(N) if gref[i]>1e-9]
    inner=range(free[0]+5,free[-1]-4)
    r4=max(abs(Ag4[i]-f[i]) for i in inner); r2=max(abs(Ag2[i]-f[i]) for i in inner)
    print(case,'deep free resid: 4th',f'{r4:.4f}','2nd',f'{r2:.4f}')
