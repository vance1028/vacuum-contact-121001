import math
exec(open('/workspace/scratch/radius2.py').read().split('def load')[0])
a=0.6
def gex(r):
    d=max(0.0,r-a)
    return d**4*(1-r)**2
n=64; N=n+1
L=build_L(n); A=matmul(L,L)
gtrue=[gex(i/n) for i in range(N)]
f=matvec(A,gtrue)
fscale=max(1.0,abs(max(f,key=abs)))
contact=[True]*n+[True]
sigs=[]
for it in range(60):
    idx=[i for i in range(n) if not contact[i]]
    g=[0.0]*N
    if idx:
        Aff=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff,[f[i] for i in idx])
        for t,i in enumerate(idx): g[i]=sub[t]
    Ag=matvec(A,g)
    R=[f[i]-Ag[i] if contact[i] else 0.0 for i in range(N)]
    gneg=tuple(i for i in idx if g[i]<-1e-10)
    rneg=tuple(i for i in range(n) if contact[i] and R[i]<-1e-9*fscale)
    sig=(gneg,rneg)
    print(it,'nf',len(idx),'gneg',gneg[:3],'rneg',rneg[:3])
    if not gneg and not rneg: print('CONV'); break
    if sig in sigs: print('CYCLE at',it); break
    sigs.append(sig)
    for i in gneg: contact[i]=True
    for i in rneg: contact[i]=False
