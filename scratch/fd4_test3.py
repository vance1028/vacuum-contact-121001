import math, sys
sys.path.insert(0,'/workspace/scratch')
from fd4 import build_L4, matmul, matvec
# test L accuracy directly on g(r)=r^4: L g = 16 r^2 ; L2 g = L(16 r^2)=64
# and g=r^6: L = 48 r^4, L2 = L(48 r^4)=48*16 r^2=768 r^2
def test(gfun, Lfun, L2fun, n):
    N=n+1
    g=[gfun(i/n) for i in range(N)]
    L=build_L4(n); Lg=matvec(L,g); A=matmul(L,L); L2g=matvec(A,g)
    errL=max(abs(Lg[i]-Lfun(i/n)) for i in range(2,n-2))
    errL2=max(abs(L2g[i]-L2fun(i/n)) for i in range(4,n-4))
    # center
    return errL,errL2,Lg[0],Lfun(0.0),L2g[0],L2fun(0.0)
n=128
print('r^4:',test(lambda r:r**4, lambda r:16*r*r, lambda r:64.0, n))
print('r^6:',test(lambda r:r**6, lambda r:48*r**4, lambda r:768*r*r, n))
print('r^2:',test(lambda r:r*r, lambda r:4.0, lambda r:0.0, n))
