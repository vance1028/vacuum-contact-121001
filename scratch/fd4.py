import math

def derivative_weights(ts, deriv):
    m=len(ts)
    V=[[t**k for t in ts] for k in range(m)]
    b=[0]*m; b[deriv]=math.factorial(deriv)
    M=[V[r][:]+[b[r]] for r in range(m)]
    for r in range(m):
        p=max(range(r,m),key=lambda q:abs(M[q][r])); M[r],M[p]=M[p],M[r]
        for q in range(m):
            if q==r: continue
            fc=M[q][r]/M[r][r]
            for s in range(r,m+1): M[q][s]-=fc*M[r][s]
    return [M[r][m]/M[r][r] for r in range(m)]

def build_L4(n):
    h=1.0/n; N=n+1
    L=[[0.0]*N for _ in range(N)]
    # center: axisymmetric L(0)=4c1 for g=g0+c1 r^2+c2 r^4+...
    # exact for r^2 and r^4: L(0)=(16 g1 - g2 - 15 g0)/(3 h^2)
    L[0][0]=-5.0/h**2; L[0][1]=16.0/(3.0*h**2); L[0][2]=-1.0/(3.0*h**2)
    # interior 2..n-2: standard central stencils
    for i in range(2,n-1):
        r=i*h
        # g'': (-g_{i-2}+16g_{i-1}-30g_i+16g_{i+1}-g_{i+2})/(12 h^2)
        for t,wv in ((-2,-1.0),(-1,16.0),(0,-30.0),(1,16.0),(2,-1.0)):
            L[i][i+t]+=wv/(12.0*h**2)
        # g'/r: (g_{i-2}-8g_{i-1}+8g_{i+1}-g_{i+2})/(12 h) / r
        for t,wv in ((-2,1.0),(-1,-8.0),(1,8.0),(2,-1.0)):
            L[i][i+t]+=wv/(12.0*r*h)
    # node 1 one-sided
    i=1; r=i*h
    ts=[t-i for t in range(0,6)]
    w1=derivative_weights(ts,1); w2=derivative_weights(ts,2)
    for jj,t in enumerate(ts):
        L[i][i+t]+=w2[jj]/h**2 + w1[jj]/(r*h)
    # node n-1 with ghost n+1 = n-1
    i=n-1; r=i*h
    ts=[t for t in range(-5,2)]  # nodes n-6..n+1
    w1=derivative_weights(ts,1); w2=derivative_weights(ts,2)
    for jj,t in enumerate(ts):
        node=i+t
        coeff=w2[jj]/h**2 + w1[jj]/(r*h)
        if node==n+1: node=n-1
        L[i][node]+=coeff
    # node n clamped: ghost n+1=n-1; ghost n+2: slope stencil 0 -> g_{n+2}=g_{n-2}
    i=n; r=1.0
    ts=[t for t in range(-4,3)]
    w1=derivative_weights(ts,1); w2=derivative_weights(ts,2)
    for jj,t in enumerate(ts):
        node=i+t
        coeff=w2[jj]/h**2 + w1[jj]/(r*h)
        if t==1: node=n-1
        elif t==2: node=n-2
        L[i][node]+=coeff
    return L

def matmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]
def matvec(A,v): return [sum(A[i][j]*v[j] for j in range(len(v))) for i in range(len(A))]
