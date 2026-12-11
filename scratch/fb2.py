import csv, math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
def solve_dense(A,b):
    n=len(A)
    M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        piv=M[i][i]
        for k in range(n):
            if k==i: continue
            fc=M[k][i]/piv
            for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]
def fb_newton(n,f,eps=1e-12,maxit=100):
    L=build_L4(n); A=matmul(L,L); m=n
    Ab=[[A[i][j] for j in range(m)] for i in range(m)]
    g=solve_dense(Ab,[f[i] for i in range(m)])  # unconstrained init
    fb0=None
    def resid(gg):
        gf=gg+[0.0]; Ag=matvec(A,gf)[:m]
        nn=0.0
        for i in range(m):
            Ri=f[i]-Ag[i]
            psi=math.sqrt(gg[i]**2+Ri**2+eps**2)-gg[i]-Ri
            nn+=psi*psi
        return math.sqrt(nn)
    for it in range(maxit):
        nrm=resid(g)
        if fb0 is None: fb0=nrm
        if nrm<1e-10*max(1.0,fb0): break
        gf=g+[0.0]; Ag=matvec(A,gf)[:m]
        R=[f[i]-Ag[i] for i in range(m)]
        J=[[0.0]*m for _ in range(m)]
        for i in range(m):
            s=math.sqrt(g[i]**2+R[i]**2+eps**2)
            dgi=g[i]/s-1.0; dRi=R[i]/s-1.0
            for j in range(m):
                J[i][j]=dgi*(1.0 if i==j else 0.0) - dRi*Ab[i][j]
        F=[]
        for i in range(m):
            F.append(math.sqrt(g[i]**2+R[i]**2+eps**2)-g[i]-R[i])
        dx=solve_dense(J,[-x for x in F])
        tau=1.0
        for _ls in range(40):
            gt=[g[i]+tau*dx[i] for i in range(m)]
            if resid(gt)<(1-1e-4*tau)*nrm: break
            tau*=0.5
        g=[g[i]+tau*dx[i] for i in range(m)]
    gfull=g+[0.0]
    Ag=matvec(A,gfull)
    Rfull=[0.0]*(n+1)
    for i in range(m):
        r=f[i]-Ag[i]
        Rfull[i]=r if r>0 else 0.0
    return gfull,Rfull,it+1,fb0,resid(g)
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it,fb0,fbfin=fb_newton(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    edge=max((i/n for i in range(n) if g[i]<=1e-9),default=0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'FB iters',it,'fb0',f'{fb0:.3e}','fbfin',f'{fbfin:.3e} edge',f'{edge:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e}')
