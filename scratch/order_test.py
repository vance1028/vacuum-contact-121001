# Physical convergence test: smooth external load quartic + vacuum bands; compare solver across grids
# using a fine-grid (n=1024) solution as reference, measure gap and curvature order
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
        Rint=[Ag[i]-f[i] for i in range(k)]
        ming=min((g[i] for i in idx),default=0.0)
        return g,Ag,Rint,ming
    k=n-1
    for it in range(maxit):
        g,Ag,Rint,ming=evaluate(k)
        rneg=[i for i in range(k) if Rint[i]<-tolR]
        gneg=[i for i in range(k+1,n) if g[i]<-1e-10]
        if not rneg and not gneg:
            R=[0.0]*N
            for i in range(k): R[i]=Rint[i]
            R[k]=Ag[k]-f[k]
            return g,R,k
        if gneg: k=max(gneg)
        elif rneg: k=min(rneg)-1
    raise RuntimeError('no conv')
# use case-first physical load analytic: f0+a r^2-r^4 + outer vacuum in band 0.78-0.92 (representative)
def fphys(r):
    base=-0.38950081+1.2482*r*r-r**4
    vac=-60.0 if 0.78<=r<=0.92 else 0.0   # scaled vacuum representative
    return base+vac
def interp(gg,n,r):
    u=max(0.0,min(1.0,r))*n; i=min(n-1,int(u)); t=u-i
    return gg[i]*(1-t)+gg[i+1]*t
sols={}
for n in (64,128,256,512,1024):
    f=[fphys(i/n) for i in range(n+1)]
    g,R,k=solve_contact(n,f)
    sols[n]=g
fine=sols[1024]
def gap_err(n):
    return max(abs(interp(sols[n],n,i/256)-interp(fine,1024,i/256)) for i in range(257))
for n in (64,128,256,512):
    print(f'n={n} gap err vs fine={gap_err(n):.3e}')
for (n1,n2,n3) in [(64,128,256),(128,256,512),(256,512,1024)]:
    e1=gap_err(n1); e2=gap_err(n2); e3=gap_err(n3)
    print(f'order {n1}/{n2}/{n3}: p12={math.log(e1/e2)/math.log(2):.3f} p23={math.log(e2/e3)/math.log(2):.3f}')
