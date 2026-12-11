import csv, math
exec(open('/workspace/scratch/final_lcp.py').read().split('def solve_contact')[0])
def solve_contact(n,f,maxit=300):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    tolR=1e-8*fscale + 1e-12
    # evaluate candidate k; feasible if ALL contact reactions (0..k) >= -tol and free gap >= 0
    def evaluate(k):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rall=[Ag[i]-f[i] for i in range(k+1)]
        ming=min((g[i] for i in idx),default=0.0)
        return g,Ag,Rall,ming
    # bisection: feasibility of reactions holds for small k; gap feasibility holds for large k
    # find largest k with min Rall >= -tol
    lo,hi=0,n-1
    # check monotonic: scan a few to establish
    while lo<hi:
        mid=(lo+hi+1)//2
        _,_,Rall,_=evaluate(mid)
        if min(Rall)>=-tolR: lo=mid
        else: hi=mid-1
    kR=lo
    # find smallest k with min gap >= 0
    lo,hi=0,n-1
    while lo<hi:
        mid=(lo+hi)//2
        _,_,_,ming=evaluate(mid)
        if ming < -1e-10: lo=mid+1
        else: hi=mid
    kg=lo
    # feasible k must satisfy both: choose k in [kg, kR] closest to midpoint; if empty pick kg
    if kg<=kR: k=(kg+kR)//2
    else: k=kg
    g,Ag,Rall,ming=evaluate(k)
    R=[0.0]*N
    for i in range(k+1): R[i]=max(0.0,Rall[i])
    return g,R,k,(kg,kR)
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,k,bounds=solve_contact(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'k',k,'r',f'{k/n:.4f} ref',f'{max(i/n for i in range(n) if gref[i]<=1e-9):.4f} bounds(kg,kR)=({bounds[0]},{bounds[1]}) gapErr',f'{eg:.3e} rel {eg/max(gref):.4f}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} resid',f'{rf:.2e} minG',f'{min(g):.2e}')
