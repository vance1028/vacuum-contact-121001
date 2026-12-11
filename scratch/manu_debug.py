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
# unconstrained solve should recover gtrue exactly since gtrue>=0
idx=list(range(n))
Aff=[[A[i][j] for j in idx] for i in idx]
g=solve_dense(Aff,[f[i] for i in idx])+[0.0]
print('unconstrained err',max(abs(g[i]-gtrue[i]) for i in range(N)))
print('min g',min(g),'# neg',sum(1 for x in g if x<-1e-12))
# so unconstrained IS the LCP solution (g>=0). Test active set starting all-contact:
contact=[True]*n+[True]
for it in range(20):
    idx=[i for i in range(n) if not contact[i]]
    gg=[0.0]*N
    if idx:
        Aff2=[[A[i][j] for j in idx] for i in idx]
        sub=solve_dense(Aff2,[f[i] for i in idx])
        for t,i in enumerate(idx): gg[i]=sub[t]
    Ag=matvec(A,gg)
    R=[f[i]-Ag[i] if contact[i] else 0.0 for i in range(N)]
    rneg=[i for i in range(n) if contact[i] and R[i]<-1e-9]
    gneg=[i for i in idx if gg[i]<-1e-10]
    print(it,'nfree',len(idx),'rneg',len(rneg),'gneg',gneg[:3],'minR',min((R[i] for i in range(n) if contact[i]),default=0))
    if not rneg and not gneg: print('CONV'); break
    if rneg: contact[min(rneg,key=lambda i:R[i])]=False
    elif gneg: contact[min(gneg,key=lambda i:gg[i])]=True
