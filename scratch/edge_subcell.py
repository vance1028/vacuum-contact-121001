import csv, math
def build_L(n):
    h=1.0/n; N=n+1; L=[[0.0]*N for _ in range(N)]
    L[0][0]=-4/h**2; L[0][1]=4/h**2; L[n][n]=-2/h**2
    L[n][n-1]=(1/h**2-1/(2*h))+(1/h**2+1/(2*h))
    for i in range(1,n):
        ri=i*h
        L[i][i-1]=1/h**2-1/(2*ri*h); L[i][i]=-2/h**2; L[i][i+1]=1/h**2+1/(2*ri*h)
    return L
def matmul(A,B):
    return [[sum(A[i][t]*B[t][j] for t in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def matvec(A,v): return [sum(A[i][j]*v[j] for j in range(len(v))) for i in range(len(A))]
def solve_dense(A,b):
    n=len(A); M=[A[i][:]+[b[i]] for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda k:abs(M[k][i])); M[i],M[p]=M[p],M[i]
        for k in range(n):
            if k!=i:
                fc=M[k][i]/M[i][i]
                for j in range(i,n+1): M[k][j]-=fc*M[i][j]
    return [M[i][n]/M[i][i] for i in range(n)]
def load(path):
    with open(path) as fh: return list(csv.DictReader(fh))
def num(rows): return [{k:float(v) for k,v in d.items()} for d in rows]
for case in ('first','second'):
    ref=num(load(f'/workspace/cases/{case}/reference.csv'))
    pres=num(load(f'/workspace/cases/{case}/pressure.csv'))
    n=len(ref)-1; N=n+1
    f=[x['net_force'] for x in pres]; gref=[x['gap'] for x in ref]
    L=build_L(n); A=matmul(L,L)
    k=101 if case=='first' else 67
    idx=list(range(k+1,n)); g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[Ag[i]-f[i] for i in range(k)]
    h=1.0/n
    # extrapolate R(r) through last stable interior nodes k-3,k-2 to zero crossing
    pts=[k-4,k-3,k-2]
    # linear fit on these
    xs=[i*h for i in pts]; ys=[R[i] for i in pts]
    mx=sum(xs)/3; my=sum(ys)/3
    slope=sum((xs[i]-mx)*(ys[i]-my) for i in range(3))/sum((xs[i]-mx)**2 for i in range(3))
    rzero=(0-my)/slope+mx
    refedge=max(i for i in range(n) if gref[i]<=1e-9)*h
    print(case,'subcell edge',f'{rzero:.5f} ref node edge',f'{refedge:.5f}')
