import csv, math
def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]

def recover_q(case):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    n=len(ref)-1; dr=1.0/n
    r=[x['r'] for x in ref]; g=[x['gap'] for x in ref]
    def d1(v,i): return (v[i-2]-8*v[i-1]+8*v[i+1]-v[i+2])/(12*dr)
    def d2(v,i): return (-v[i-2]+16*v[i-1]-30*v[i]+16*v[i+1]-v[i+2])/(12*dr**2)
    def L(v,i): return d2(v,i)+d1(v,i)/r[i]
    Lg=[0.0]*(n+1)
    for i in range(2,n-1): Lg[i]=L(g,i)
    q=[0.0]*(n+1)
    for i in range(4,n-3):
        d2L=(-Lg[i-2]+16*Lg[i-1]-30*Lg[i]+16*Lg[i+1]-Lg[i+2])/(12*dr**2)
        d1L=(Lg[i-2]-8*Lg[i-1]+8*Lg[i+1]-Lg[i+2])/(12*dr)
        q[i]=d2L+d1L/r[i]
    free=[i for i in range(n+1) if g[i]>1e-8]
    return r,q,free

for case in ('first','second'):
    r,q,free=recover_q(case)
    n=len(r)-1
    # polynomial least squares in x=r^2 on free region interior
    lo,hi=free[0]+3, free[-1]-3
    X=[r[i]**2 for i in range(lo,hi)]; Y=[q[i] for i in range(lo,hi)]
    for deg in (6,8,10,12):
        m=deg+1
        # normal equations
        A=[[0.0]*m for _ in range(m)]; b=[0.0]*m
        for x,y in zip(X,Y):
            xp=[1.0]
            for k in range(1,2*deg+1): xp.append(xp[-1]*x)
            for i in range(m):
                b[i]+=y*xp[i]
                for j in range(m): A[i][j]+=xp[i+j]
        # gaussian elim
        M=[row[:]+[b[i]] for i,row in enumerate(A)]
        for i in range(m):
            p=max(range(i,m), key=lambda k: abs(M[k][i]))
            M[i],M[p]=M[p],M[i]
            for k in range(m):
                if k==i: continue
                fct=M[k][i]/M[i][i]
                for j in range(i,m+1): M[k][j]-=fct*M[i][j]
        c=[M[i][m]/M[i][i] for i in range(m)]
        err=max(abs(sum(c[k]*x**k for k in range(m))-y) for x,y in zip(X,Y))
        print(case,'deg',deg,'max fit err in free:',f'{err:.3f}')
        if deg==10:
            # extrapolate to contact region and compare with f
            pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
            ff=[x['net_force'] for x in pres]
            cerr=max((abs(sum(c[k]*r[i]**(2*k) for k in range(m))-ff[i]), r[i]) for i in range(5,lo-2))
            print('   contact-region extrapolation max abs diff:', f'{cerr[0]:.4f} at r={cerr[1]:.3f}')
            print('   coeffs:', [f'{x:.5g}' for x in c])
