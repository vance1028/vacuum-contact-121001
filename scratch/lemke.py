# Murty-style principal pivoting for LCP (M, q): find w=Mz+q, w>=0,z>=0,w'z=0
# Here M=A (SPD), q=-f; unknown z=g>=0, w=Ag-f=R>=0. Use Bland-ratio principal pivoting.
import csv, math
exec(open('/workspace/scratch/radius2.py').read().split('def load')[0])
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

def lcp_pp(M,q,maxit=2000):
    n=len(M)
    # basis: for each variable, z (gap) basic or w (reaction) basic.
    # start: all w basic: w=q (z=0). If q>=0 done.
    z=[0.0]*n
    status=['w']*n  # 'w' basic (z=0 constraint), 'z' basic (w=0 equation)
    for it in range(maxit):
        # compute w = Mz+q
        w=[q[i]+sum(M[i][j]*z[j] for j in range(n)) for i in range(n)]
        neg=[i for i in range(n) if w[i] < -1e-10*max(1.0,abs(max(q,key=abs)))]
        if not neg:
            return z,w,it+1
        # choose driving variable: smallest index negative w (Bland) -> move i to z-basic
        drive=min(neg)
        # pivot: z_drive increases from 0 while keeping other z-basic variables' w=0,
        # until either driving w reaches 0 or some z-basic variable hits 0 (blocking).
        # Solve column: d w / d z_drive with all current z-basic w held 0.
        zbasic=[j for j in range(n) if status[j]=='z']
        # system on z-basic indices: M[ZB,ZB] dz[ZB] = - column drive at ZB, with dz_drive=1
        allz=sorted(set(zbasic+[drive]))
        m=len(allz); idx={j:t for t,j in enumerate(allz)}
        A2=[[M[j][k] for k in allz] for j in allz]
        b2=[(1.0 if j==drive else 0.0) for j in allz]
        dz=solve_dense(A2,b2)
        # rate of w at currently w-basic nodes: dw_i = M[i,allz].dz
        # maximum step theta: w_i + theta dw_i >= 0 for w-basic i, and z_j+theta dz_j>=0 for z-basic
        theta=float('inf'); blocker=None
        for i in range(n):
            if status[i]=='w':
                dwi=sum(M[i][allz[t]]*dz[t] for t in range(m))
                if dwi < -1e-30:
                    th=-w[i]/dwi
                    if th<theta: theta=th; blocker=i
            else:
                dzi=dz[idx[i]]
                if dzi < -1e-30:
                    th=-z[i]/dzi
                    if th<theta: theta=th; blocker=i
        if not math.isfinite(theta):
            # ray termination; take small step
            theta=1.0
        for t,j in enumerate(allz):
            z[j]+=theta*dz[t]
        status[drive]='z'
        if blocker is not None and blocker!=drive and status[blocker]=='z':
            status[blocker]='w'
    raise RuntimeError('LCP no convergence')

for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]; Rref=[x['reaction'] for x in ref]
    L=build_L(n); A=matmul(L,L)
    M=[[A[i][j] for j in range(n)] for i in range(n)]
    q=[-f[i] for i in range(n)]
    z,w,it=lcp_pp(M,q)
    g=z+[0.0]
    R=[x if x>0 else 0.0 for x in w]+[0.0]
    eg=max(abs(g[i]-gref[i]) for i in range(n+1))
    eR=max(abs(R[i]-Rref[i]) for i in range(n+1))
    h=1.0/n
    def integ(v): return 2*math.pi*sum(0.5*((i*h)*v[i]+((i+1)*h)*v[i+1])*h for i in range(n))
    edge=max((i/n for i in range(n) if g[i]<=1e-10),default=0)
    print(case,'LCP iters',it,'edge',f'{edge:.4f} gapErr',f'{eg:.3e} rel {eg/max(gref):.4f} Rerr',f'{eR:.3e}')
    print('  intR',f'{integ(R):.6f} ref',f'{integ(Rref):.6f} minG',f'{min(g):.2e} maxR',f'{max(R[:-1]):.3f}')
