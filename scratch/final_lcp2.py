import csv, math
exec(open('/workspace/scratch/final_lcp.py').read().split('# constant load test')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it,k=solve_contact(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'it',it,'edge r',f'{k/n:.4f} (ref {max(i/n for i in range(n) if gref[i]<=1e-9):.4f}) gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e} Rb',f'{R[k]:.4f} resid',f'{rf:.2e}')
