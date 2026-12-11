import math
exec(open('/workspace/scratch/solver7.py').read().split('def load')[0])

# Manufactured problem: g_exact = (1-r^2)^2 * sin(pi*r^2) (clamped: g(1)=0, g'(1)=0; smooth center)
# contact obstacle at g=0: g_exact>=0 everywhere, touches at r=1 only -> no interior contact, pure BVP check
def gex(r): return (1-r*r)**2 * math.sin(math.pi*r*r)
# L = d2 + 1/r d1 ; compute L2 g analytically via finite differences at fine grid for RHS
def rhs(n):
    h=1.0/n
    def Lv(v,i):
        r=i*h
        if i==0: return 4*(v[1]-v[0])/h**2
        return (v[i+1]-2*v[i]+v[i-1])/h**2 + (v[i+1]-v[i-1])/(2*r*h)
    g=[gex(i*h) for i in range(n+1)]
    Lg=[Lv(g,i) if i<n else 0.0 for i in range(n+1)]
    # boundary node n L via ghost g_{n+1}=g_{n-1}
    Lg[n]=-2/h**2*g[n] + ((1/h**2-1/(2*h))+(1/h**2+1/(2*h)))*g[n-1]
    f=[Lv(Lg,i) if i<n else 0.0 for i in range(n+1)]
    Lg2=Lg
    f[n]=-2/h**2*Lg2[n] + ((1/h**2-1/(2*h))+(1/h**2+1/(2*h)))*Lg2[n-1]
    return f,g
for n in (32,64,128,256):
    f,ge=rhs(n)
    L=build_L(n); A=matmul(L,L)
    # all-free solve (no interior contact), node n pinned: solve 0..n-1
    idx=list(range(n))
    Aff=[[A[i][j] for j in idx] for i in idx]
    g=solve_dense(Aff,[f[i] for i in idx])+[0.0]
    err=max(abs(g[i]-ge[i]) for i in range(n+1))
    print('n=',n,'pure BVP max gap err',f'{err:.3e}')
