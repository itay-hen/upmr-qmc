"""Variational upper bound on equilibrium E per vertex, shifted convention."""
import numpy as np
x=.16
r=1.7
beta=64
# Four spins on one selected edge, monomers 0,1 and dimer 2,3.
v=np.arange(16)
sz=np.array([.5-((v>>i)&1) for i in range(4)])
H=np.diag(x*(sz[2]-sz[3])+3*r/4)
for i,j,J in [(2,3,r),(0,2,1),(0,3,1),(1,2,1),(1,3,1)]:
    H[v,v]+=J*sz[i]*sz[j]
    u=v[sz[i]!=sz[j]]
    H[u,u^(1<<i)^(1<<j)]=J/2
tet=np.linalg.eigvalsh(H)[0]
singlet=r/2-np.hypot(r/2,x)
trial=.5*tet+1.5*singlet
print('tetramer',tet,'unmatched dimer',singlet,'trial',trial,'upper bound',trial+5*np.log(2)/beta)
