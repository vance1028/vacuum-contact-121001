import csv, math
exec(open('/workspace/scratch/final_lcp.py').read().split('def solve_contact')[0])
def solve_contact(n,f,maxit=300):
    L=build_L(n); A=matmul(L,L); N=n+1
    fscale=max(1.0,abs(max(f,key=abs)))
    tolR=1e-8*fscale + 1e-12
    k=n-1
    for it in range(maxit):
        idx=list(range(k+1,n))
        g=[0.0]*N
        if idx:
            Aff=[[A[i][j] for j in idx] for i in idx]
            sub=solve_dense(Aff,[f[i] for i in idx])
            for t,i in enumerate(idx): g[i]=sub[t]
        Ag=matvec(A,g)
        Rint=[Ag[i]-f[i] for i in range(k)]
        ming=min((g[i] for i in idx),default=0.0)
        rneg=[i for i in range(k) if Rint[i] < -tolR]
        gneg=[i for i in idx if g[i] < -1e-10]
        if not rneg and not gneg:
            # try expanding contact one more node while feasible (prefer largest contact disk)
            if k+1 < n:
                k2=k+1
                idx2=list(range(k2+1,n)); g2=[0.0]*N
                if idx2:
                    Aff2=[[A[i][j] for j in idx2] for i in idx2]
                    s2=solve_dense(Aff2,[f[i] for i in idx2])
                    for t,i in enumerate(idx2): g2[i]=s2[t]
                Ag2=matvec(A,g2)
                R2=[Ag2[i]-f[i] for i in range(k2)]
                if min(g2[i] for i in idx2)>=-1e-10 and (not R2 or min(R2)>=-tolR):
                    k=k2; continue
            R=[0.0]*N
            for i in range(k): R[i]=Ag[i]-f[i]
            R[k]=max(0.0,Ag[k]-f[k])
            return g,R,it,k
        if gneg: k=max(gneg)
        elif rneg: k=min(rneg)-1
    raise RuntimeError('no conv')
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
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    print(case,'it',it,'edge r',f'{k/n:.4f} ref',f'{max(i/n for i in range(n) if gref[i]<=1e-9):.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f}')
