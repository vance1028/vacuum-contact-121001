# Derive proper axisymmetric center stencils by series expansion, then unit test
import math, sys
sys.path.insert(0,'/workspace/scratch')

# For smooth axisym g(r)=sum c_k r^(2k): L g = 4 c1 + 16 c2 r^2 + 36 c3 r^4 + 64 c4 r^6 ...
# L^2 g at 0: L applied to L g (which is also even series): L g = 4c1 + 16c2 r^2 + 36c3 r^4 + ...
#   constant of L g: 4c1, r^2 coeff: 16c2 -> L(Lg)(0) = 4*(16c2)=64 c2
# Build L row at 0 so Lg(0)=4c1 exactly using g0,g1,g2:
#   g1=g0+c1 h2+c2 h4 ; g2=g0+4c1 h2+16c2 h4
#   4 g1 - g2 - 3 g0 = 4(c1 h2+c2 h4)-(4c1 h2+16c2 h4) = -12 c2 h4 (no c1!) -> gives c2
#   c1: g1-g0 = c1 h2+c2 h4, with c2 from above => c1 h2 = (g1-g0)+ (4g1-g2-3g0)/12
#   4 c1 = [4(g1-g0) + (4g1-g2-3g0)/3]/h2
#      = [12g1-12g0+4g1-g2-3g0]/(3h2) = (16 g1 - g2 -15 g0)/(3 h2)
w0,w1,w2=-15.0/3,16.0/3,-1.0/3
print('center L weights /h2:',w0,w1,w2)
# verify: g=r^4: c2=1 => Lg(0) should 0; g=r^2 c1=1 => Lg=4
h=0.01
for (fun,expect) in [(lambda r:r*r,4.0),(lambda r:r**4,0.0),(lambda r:r**6,0.0),(lambda r:1+r**2+0.5*r**4,4.0)]:
    val=(w0*fun(0)+w1*fun(h)+w2*fun(2*h))/h**2
    print(expect,val)
# L2 at center: Lg = 4c1 +16c2 r^2+36c3 r^4..., apply same center formula to Lg:
# L2g(0) = (16 Lg(h) - Lg(2h) -15 Lg(0))/(3 h2); Lg(h)=16c2 h2+36c3 h4+64c4 h6...,
# numerator: 16(16c2 h2+...) -(16c2*4 h2+...) - 0 = (256-64)c2 h2 =192 c2 h2 /3h2=64 c2 good
# So A=L*L center row computed via matrix product is consistent as long as L row 0 exact for c1.
# But matrix product A[0][j]=sum_t L[0][t] L[t][j]: rows t=1,2 also must be exact for r^4/r^6 coeffs.
