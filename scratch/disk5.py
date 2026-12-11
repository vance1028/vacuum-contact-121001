import math
exec(open('/workspace/scratch/disk.py').read().split('def solve_disk')[0])
def eval_k(n,A,f,k):
    N=n+1
    idx=list(range(k+1,n))
    g=[0.0]*N
    if idx:
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[f[i]-Ag[i] for i in range(k)]
    ming=min((g[i] for i in idx),default=0.0)
    return g,Ag,Rint,ming
def solve_disk(n,f):
    L=build_L(n); A=matmul(L,L); fscale=max(1.0,abs(max(f,key=abs)))
    # feasibility in k: need interior R>=0 (shrinks with k) and free g>=0 (grows with k)
    # bisection: find smallest k with min free gap >= 0, then verify interior reactions; adjust
    lo,hi=0,n-1
    # first check monotonicity direction empirically: gap feasibility monotone in k
    while lo<hi:
        mid=(lo+hi)//2
        g,Ag,Rint,ming=eval_k(n,A,f,mid)
        if ming < -1e-10: lo=mid+1   # need larger contact
        else: hi=mid
    k=lo
    # now walk k upward while interior reactions negative (need smaller contact)
    for _ in range(n):
        g,Ag,Rint,ming=eval_k(n,A,f,k)
        rneg=[i for i in range(k) if Rint[i]<-1e-9*fscale]
        gneg=ming<-1e-10
        if not rneg and not gneg:
            R=[0.0]*(n+1)
            for i in range(k): R[i]=f[i]-Ag[i]
            R[k]=f[k]-Ag[k]
            return g,R,k
        if rneg: k-=1
        else: k+=1
        if k<0 or k>=n: raise RuntimeError('boundary out of range')
    raise RuntimeError('no conv')
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
sols={}
for n in (64,128,256,512):
    f=[-1.0]*(n+1)
    g,R,k=solve_disk(n,f)
    sols[n]=g
    print(f'n={n} edge r={k/n:.4f} peak={max(g):.6f} minG={min(g):.2e} minR={min(R[:max(1,k)]):.4f} Rb={R[k]:.3f}')
for (n1,n2,n3) in [(64,128,256),(128,256,512)]:
    d12=math.sqrt(sum((interp(sols[n1],n1,i/64)-interp(sols[n2],n2,i/64))**2 for i in range(65))/65)
    d23=math.sqrt(sum((interp(sols[n2],n2,i/64)-interp(sols[n3],n3,i/64))**2 for i in range(65))/65)
    print(f'levels {n1},{n2},{n3}: order ~ {math.log(d12/d23)/math.log(n2/n1):.3f}')
