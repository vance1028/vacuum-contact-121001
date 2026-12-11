import csv, math
exec(open('/workspace/scratch/final_lcp.py').read().split('def solve_contact')[0])
def solve_contact(n,f,maxit=300):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    tolR=1e-8*fscale + 1e-12
    def evaluate(k):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[Ag[i]-f[i] for i in range(k)]   # interior only; node k boundary excluded
        Rb=Ag[k]-f[k]
        ming=min((g[i] for i in idx),default=0.0)
        return g,Ag,Rint,Rb,ming
    # largest k with interior reactions >= -tol
    lo,hi=0,n-1
    while lo<hi:
        mid=(lo+hi+1)//2
        _,_,Rint,_,_=evaluate(mid)
        if not Rint or min(Rint)>=-tolR: lo=mid
        else: hi=mid-1
    kR=lo
    # smallest k with free gap >= 0
    lo,hi=0,n-1
    while lo<hi:
        mid=(lo+hi)//2
        _,_,_,_,ming=evaluate(mid)
        if ming < -1e-10: lo=mid+1
        else: hi=mid
    kg=lo
    k=max(kg,min(kR, n-2))
    if kg<=kR: k=kR   # prefer largest disk with valid interior support
    g,Ag,Rint,Rb,ming=evaluate(k)
    R=[0.0]*N
    for i in range(k): R[i]=Rint[i]
    R[k]=Rb  # report boundary concentrated reaction separately
    return g,R,k,(kg,kR),Rb
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,k,bounds,Rb=solve_contact(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    print(case,'k',k,'r',f'{k/n:.4f} ref',f'{max(i/n for i in range(n) if gref[i]<=1e-9):.4f} bounds',bounds,'gapErr',f'{eg:.3e} rel {eg/max(gref):.4f}')
    print('  intR(interior)',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} Rb',f'{Rb:.4f} minG',f'{min(g):.2e}')
