"""Rank and folded split R-hat on the second half of recorded visits."""
from pathlib import Path
import numpy as np
from scipy.stats import rankdata, norm

def rhat(y):
    z=norm.ppf((rankdata(y)-.375)/(y.size+.25)).reshape(y.shape)
    w=z.var(axis=1,ddof=1).mean()
    return np.sqrt(1-1/z.shape[1]+z.mean(axis=1).var(ddof=1)/w) if w else float('inf')

for mode in ('path','cluster','global','repeat','confirm'):
    files=sorted((Path(__file__).parent/'traces').glob(mode+'_*.csv'))
    if len(files)<6: continue
    runs=[np.loadtxt(f,delimiter=',',skiprows=1) for f in files]
    n=min(map(len,runs))//4
    print(mode,len(runs),n,'visits per split')
    for name,y in zip(['E','q','rho','x','y','psi2','anis','pairs'],np.stack([x[-2*n:,1:] for x in runs]).transpose(2,0,1)):
        m=y.mean(axis=1)
        s=y.reshape(-1,n)
        print(name,'Rhat %.4f'%max(rhat(s),rhat(abs(s-np.median(s)))),'means',m.round(5))
