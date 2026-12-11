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
    g=[0.0]*m
    fb0=None
    for it in range(maxit):
        gf=g+[0.0]
        Ag=matvec(A,gf)[:m]
        R=[f[i]-Ag[i] for i in range(m)]
        # FB psi and Jacobian
        F=[0.0]*m; dg=[0.0]*m; dR=[0.0]*m
        nrm=0.0
        for i in range(m):
            s=math.sqrt(g[i]**2+R[i]**2+eps**2)
            psi=s-g[i]-R[i]
            F[i]=psi; nrm+=psi*psi
            dg[i]=g[i]/s-1.0
            dR[i]=R[i]/s-1.0
        nrm=math.sqrt(nrm)
        if fb0 is None: fb0=nrm
        if nrm<1e-9*max(1.0,fb0): break
        # J_ij = dg_i delta_ij + dR_i * (-A_ij); solve J dx = -F
        J=[[0.0]*m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                J[i][j]=dg[i]*(1.0 if i==j else 0.0) - dR[i]*Ab[i][j]
        dx=solve_dense(J,[-x for x in F])
        # line search: accept step reducing ||F||
        tau=1.0
        for _ls in range(30):
            gt=[g[i]+tau*dx[i] for i in range(m)]
            gt2=gt+[0.0]; Agt=matvec(A,gt2)[:m]
            nn=0.0
            for i in range(m):
                Ri=f[i]-Agt[i]
                psi=math.sqrt(gt[i]**2+Ri**2+eps**2)-gt[i]-Ri
                nn+=psi*psi
            nn=math.sqrt(nn)
            if nn< (1-1e-4*tau)*nrm: break
            tau*=0.5
        g=[g[i]+tau*dx[i] for i in range(m)]
    gfull=g+[0.0]
    Ag=matvec(A,gfull)
    Rfull=[0.0]*(n+1)
    for i in range(m):
        r=f[i]-Ag[i]
        Rfull[i]=r if r>0 else 0.0
    return gfull,Rfull,it+1
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    g,R,it=fb_newton(n,f)
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    edge=max((i/n for i in range(n) if g[i]<=1e-9),default=0)
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    L=build_L4(n); A=matmul(L,L); Ag=matvec(A,g)
    fi=[i for i in range(n) if g[i]>1e-11]
    rf=max((abs(Ag[i]-f[i]) for i in fi),default=0)
    print(case,'FB iters',it,'edge r',f'{edge:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e} freeResid',f'{rf:.2e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e} max R',f'{max(R[:-1]):.4f}')
