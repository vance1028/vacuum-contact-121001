import math
exec(open('/workspace/scratch/disk.py').read().split('def solve_disk')[0])
n=128; N=n+1
L=build_L(n); A=matmul(L,L)
f=[-1.0]*N
fscale=1.0
k=0
for it in range(80):
    idx=list(range(k+1,n))
    g=[0.0]*N
    Aff=[[A[i][j] for j in idx] for i in idx]
    sub=solve_dense(Aff,[f[i] for i in idx])
    for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    Rint=[f[i]-Ag[i] for i in range(k)]
    ming=min((g[i] for i in idx),default=0.0)
    rneg=[i for i in range(k) if Rint[i]<-1e-9]
    gneg=[i for i in idx if g[i]<-1e-10]
    if it<15 or it%10==0:
        print(it,'k',k,'r',round(k/n,3),'minR',(f'{min(Rint):.4f}' if Rint else '-'),'ming',f'{ming:.3e}','#gneg',len(gneg),'#rneg',len(rneg))
    if not rneg and not gneg: print('CONV'); break
    if gneg: k=max(gneg)
    elif rneg: k=min(rneg)-1
