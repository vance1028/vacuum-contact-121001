import csv, math
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

def build_L4(n):
    # 4th order L = g'' + g'/r on nodes 0..n, clamped g_n=0 slope 0 (ghost g_{n+1}=g_{n-1})
    h=1.0/n; N=n+1
    L=[[0.0]*N for _ in range(N)]
    # center: axisym g'(0)=0, g''(0)=2 * coefficient; use series: g = g0 + c r^2 + ... => L(0)=4c
    # 4th order: L(0) via g(h),g(2h): g(h)=g0+c h^2+ d h^4..., g(2h)=g0+4c h^2+16d h^4
    # c=(4g(h)-3g0-g(2h))/ (3h^2) ... solve: a=g(h)-g0=c h^2+d h^4; b=g(2h)-g0=4c h^2+16d h^4
    # c h^2 = (4a-b)/12*? 4a-b = 12 d h^4? no: 4a-b=4(c h2+d h4)-(4c h2+16d h4)=-12d h4. c h2=(4a+? )... use a-? : from 16a-b=12 c h2 => c=(16a-b)/(12 h2)
    L[0][0]=-(16-1)/(12*h**2)  # g0 coeff: -(15)/(12h2)? compute below directly
    L[0][0]=0; L[0][1]=16/(12*h**2); L[0][2]=-1/(12*h**2); L[0][0]=-(16-1)/(12*h**2)
    # L(0)=4c
    for j in range(3): L[0][j]*=4
    # interior 2..n-2: standard 4th order central
    for i in range(2,n-1):
        r=i*h
        c2m, c20, c2p = -1/12, 16/12, -30/12
        L[i][i-2]=c2m/h**2; L[i][i-1]=c20/h**2; L[i][i]=c20*0-30/12/h**2
        L[i][i+1]=c20/h**2; L[i][i+2]=c2m/h**2
        c1m,c1p=8/12,8/12
        L[i][i-2]+=-1/(12*r*h); L[i][i-1]+=-8/(12*r*h); L[i][i+1]+=8/(12*r*h); L[i][i+2]+=1/(12*r*h)
    # one-sided stencils for i=1 and i=n-1,n using ghost/extra nodes
    # generic: fit 4th order derivative from 6 points; use asymmetric central for i=1 (nodes 0..4)
    def d1_d2_coeffs(i):
        # derivative weights at x=0 for offsets ks
        ks=[-i+j for j in range(6)]  # offsets for nodes 0..5 relative to i
        # build vandermonde for t=(x-x_i)/h
        import itertools
        # weights w_j s.t. sum w_j P(t_j)=P'(0) or P''(0)*? solve linear systems
        V=[[t**k for t in ks] for k in range(6)]
        # invert
        def solve(M,b):
            n2=len(M); MM=[M[r][:]+[b[r]] for r in range(n2)]
            for r in range(n2):
                p=max(range(r,n2),key=lambda q:abs(MM[q][r])); MM[r],MM[p]=MM[p],MM[r]
                for q in range(n2):
                    if q==r: continue
                    fc=MM[q][r]/MM[r][r]
                    for s in range(r,n2+1): MM[q][s]-=fc*MM[r][s]
            return [MM[r][n2]/MM[r][r] for r in range(n2)]
        b1=[0,1,0,0,0,0]; b2=[0,0,2,0,0,0]
        w1=solve(V,b1); w2=solve(V,b2)
        return ks,w1,w2
    for i in (1,n-1):
        ks,w1,w2=d1_d2_coeffs(i); r=i*h
        for jj,t in enumerate(ks):
            j=i+t
            if 0<=j<N:
                L[i][j]+=w2[jj]/h**2 + w1[jj]/(r*h)
    # node n: ghost t=1 equals node n-1 (slope 0); L uses i=n with points n-4..n+1
    # build stencil on offsets -4..2 then eliminate n+1 via g_{n+1}=g_{n-1}; also g_n=0 anyway
    ks=[-4,-3,-2,-1,0,1,2]
    V=[[t**k for t in ks] for k in range(7)]
    def solve7(M,b):
        MM=[M[r][:]+[b[r]] for r in range(7)]
        for r in range(7):
            p=max(range(r,7),key=lambda q:abs(MM[q][r])); MM[r],MM[p]=MM[p],MM[r]
            for q in range(7):
                if q==r: continue
                fc=MM[q][r]/MM[r][r]
                for s in range(r,8): MM[q][s]-=fc*MM[r][s]
        return [MM[r][7]/MM[r][r] for r in range(7)]
    w1=solve7(V,[0,1,0,0,0,0,0]); w2=solve7(V,[0,0,2,0,0,0,0])
    r=1.0
    raw={}
    for jj,t in enumerate(ks): raw[t]=(w2[jj]/h**2, w1[jj]/(r*h))
    # ghost t=1 -> node n-1 (offset -1)
    for t in ks:
        if t==1:
            L[n][n-1]+=raw[t][0]+raw[t][1]
        elif t==2:
            # offset +2 ghost: slope condition only gives g_{n+1}; need second ghost: clamped g(1)=0,g'(1)=0
            # use g_{n+2} from series with g_n=0,g_{n+1}=g_{n-1}: approximate with 2*g_{n-1} (linear extrap under zero slope)
            L[n][n-1]+=2*(raw[t][0]+raw[t][1])
        else:
            j=n+t
            if j>=0: L[n][j]+=raw[t][0]+raw[t][1]
    return L
def matmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]
def matvec(A,v): return [sum(A[i][j]*v[j] for j in range(len(v))) for i in range(len(A))]

for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; N=n+1
    f=[x['net_force'] for x in pres]
    gref=[x['gap'] for x in ref]
    L=build_L4(n); A=matmul(L,L)
    free=[i for i in range(N) if gref[i]>1e-9]
    Ag=matvec(A,gref)
    resid=max(abs(Ag[i]-f[i]) for i in free[2:-2])
    print(case,'4th-order free-region residual',f'{resid:.4f}')
