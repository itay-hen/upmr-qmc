"""Independent reductions for larger systems, checked also at ED sizes."""
import numpy as np
from math import comb
def ising(n,beta):
    # Open chain, singular values of the Majorana coupling matrix.
    def logz(j):
        a=.72*np.eye(n)+np.diag([j]+[1]*(n-2),1)
        return np.log(2*np.cosh(beta*np.linalg.svd(a,compute_uv=False))).sum()
    d=np.linalg.svd(.72*np.eye(n)+np.diag(np.ones(n-1),1),compute_uv=False)
    energy=-d@np.tanh(beta*d)
    h=1e-5
    return dict(E=energy,order=0.,local=(logz(1+h)-logz(1-h))/(8*h*beta))
def jc(n,beta):
    N=n//2+1
    sectors=[]
    for r in range(n//2+1):
        J=n/2-r
        mult=comb(n,r)-(comb(n,r-1) if r else 0)
        photons=np.array([p for p in range(4) if abs(N-p-n/2)<=J])
        if not len(photons):continue
        z=N-photons-n/2
        g=-.38*np.sqrt((photons[:-1]+1)*(J+z[:-1])*(J-z[:-1]+1))
        e,u=np.linalg.eigh(np.diag(photons+1.15*z)+np.diag(g,1)+np.diag(g,-1))
        for a,x,p in zip(e,photons@(u*u),np.exp(-beta*e)*mult):
            sectors.append([p,p*a,p*x])
    den,e,x=np.sum(sectors,axis=0)
    E=e/den;order=x/den;local=(N-order)/n-.5
    diag=order+1.15*n*local
    return dict(E=E,order=order,local=local,Ediag=diag,q=beta*(diag-E))
