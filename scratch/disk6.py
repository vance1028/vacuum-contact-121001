import math
exec(open('/workspace/scratch/disk.py').read().split('def solve_disk')[0])
n=128
L=build_L(n); A=matmul(L,L); N=n+1
f=[-1.0]*N
for k in [10,20,30,40,50,55,56,57,58,60,70,90]:
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[f[i]-Ag[i] for i in range(k)]
    ming=min(g[i] for i in idx)
    print(f'k={k} r={k/n:.3f} minRint={min(Rint):.4f} Rb={f[k]-Ag[k]:.4f} ming={ming:.3e}')
