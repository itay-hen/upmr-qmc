import numpy as np
from scipy.linalg import eigvalsh
def ed(r=1.7,x=.16,b=4):
 Z=U=M=0
 for k in range(13):
  v=np.array([j for j in range(4096) if j.bit_count()==k]); D=len(v)
  z=np.array([.5-((v>>i)&1) for i in range(12)])
  H=np.zeros((D,D));a=np.arange(D)
  for e,(i,j) in enumerate([(0,1),(0,2),(1,3),(2,3)]):
   l=4+2*e;h=l+1
   H[a,a]+=x*(z[l]-z[h])+3*r/4
   for s,t,J in [(l,h,r),(l,i,1),(h,i,1),(l,j,1),(h,j,1)]:
    H[a,a]+=J*z[s]*z[t]
    u=a[z[s]!=z[t]]
    H[u,np.searchsorted(v,v[u]^(1<<s)^(1<<t))]=J/2
  E=eigvalsh(H);w=np.exp(-b*E);Z+=w.sum();U+=w@E;M+=(k-6)**2*w.sum()
 return U/Z/4,M/Z
for beta in (4,16): print(beta,ed(b=beta))
