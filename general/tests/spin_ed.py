"""Independent Pauli ED and per-move efficiency. Run make test-spin."""
import argparse
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import numpy as np

names='baseline basis label swap pair separated subcycle reroot reroot_hb reversal exchange worm rotation refresh block timed cluster bridge euler composite split_join weighted_refresh mixture host_old host_native host_timed confluent supported_worm'.split()
parser=argparse.ArgumentParser()
parser.add_argument('--signed',action='store_true',help='reverse bond zero and check signed numerators and mean sign')
parser.add_argument('--sites',type=int,default=3)
parser.add_argument('--seeds',type=int,default=12)
parser.add_argument('--sweeps',type=int,default=24000)
parser.add_argument('--start',type=int,default=810000)
parser.add_argument('--arms',nargs='+',choices=names,default=names)
parser.add_argument('--workers',type=int,default=4)
a=parser.parse_args()
n=a.sites
if not (3<=n<=10 and a.seeds>=2 and a.sweeps>=1000):
    parser.error('use 3 through 10 sites, >=2 seeds and >=1000 sweeps')
root=Path(__file__).resolve().parent
b=1.15
X=np.array([[0.,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
def term(A,i,B=None):
    out=1.
    for k in range(n):
        factor=A if k==i else B if B is not None and k==(i+1)%n else np.eye(2)
        out=np.kron(out,factor)
    return out
H=sum((-.68-.04*(i%3))*term(Z,i,Z)+(.18-.13*(i%3))*term(Z,i)
      +(-.85-.07*(i%3))*term(X,i)-.46*term(X,i,X)-.16*term(Y,i,Y) for i in range(n))
if a.signed:
    log_abs_Z=np.logaddexp.reduce(-b*np.linalg.eigvalsh(H))
    H+=.92*term(X,0,X)+.32*term(Y,0,Y)
e,u=np.linalg.eigh(H)
p=np.exp(-b*(e-e[0]))
p/=p.sum()
prob=abs(u)**2@p
target=np.array([p@e,p@(e**2),prob@np.diag(term(Z,0)),b*(prob@H.diagonal().real-p@e)])
columns=['E','E2','Z0','q']
if a.signed:
    # Test linear estimators under |W|, avoiding a noisy ratio of means.
    target[1]=1.
    target*=np.exp(np.logaddexp.reduce(-b*e)-log_abs_Z)
    columns=['sign_E','sign','sign_Z0','sign_q']
print('# sites',n,'seeds',a.seeds,'records',a.sweeps,'seed base',a.start,'ED',*columns,target,flush=True)

def sample(params):
    arm,seed=params
    cmd=[root/'spin_driver',str(arm),str(n),str(a.sweeps),str(seed)]
    if a.signed: cmd.append('signed')
    data=np.frombuffer(subprocess.check_output(cmd),dtype=np.float64)
    x=data[2:].reshape(a.sweeps,4)
    use=x[:,2]!=0
    assert use.mean()>.1
    return data[0],data[1],x[use].mean(0),x,use

def efficiency(x,use,seconds):
    # Open worm visits have zero influence numerator. Keep all ticks on
    # the simulation clock. Pool within-chain covariance estimates.
    mean=x[use].mean()
    z=(x-mean)*use
    n=z.shape[1]
    f=np.fft.rfft(z,n=2*n,axis=1)
    c=np.fft.irfft((abs(f)**2).mean(0))[:n]/(n-np.arange(n))
    rho=c/c[0]
    tau=1+2*np.cumsum(rho[1:])
    window=np.flatnonzero(np.arange(1,n)>=6*np.maximum(1,tau))
    assert len(window) and window[0]<n//4 and tau[window[0]]>0
    ess=use.sum()/tau[window[0]]
    return ess/seconds

print('arm,cpu_s,closed,changes_thermal',*columns,*['se_'+k for k in columns],
      *['z_'+k for k in columns],*['ESS_'+columns[i]+'_s' for i in [0,2,3]],sep=',',flush=True)
bad=[]
with ThreadPoolExecutor(a.workers) as ex:
    for name in a.arms:
        j=names.index(name)
        runs=list(ex.map(sample,[(j-1,a.start+1000*j+i) for i in range(a.seeds)]))
        time,changes,means,x,use=map(np.asarray,zip(*runs))
        mean=means.mean(0)
        se=means.std(0,ddof=1)/np.sqrt(a.seeds)
        z=(mean-target)/se
        rates=[efficiency(x[:,:,k],use,time.sum()) for k in [0,2,3]]
        print(name,*('%.9g'%v for v in [time.sum(),use.mean(),changes.sum(),*mean,*se,*z,*rates]),sep=',',flush=True)
        if not np.all(abs(z)<6) or changes.sum()==0:
            bad.append(name)
if bad:
    raise SystemExit('failed ED or no observed change: '+str(bad))
