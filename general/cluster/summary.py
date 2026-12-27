"""Chain-level estimates, without assuming independent recorded configurations."""
import csv
from pathlib import Path
import numpy as np
here=Path(__file__).parent
for mode in ('path','global','cluster','repeat','confirm'):
    paths=sorted((here/'traces').glob(mode+'_*.csv'))
    if len(paths)!=6: continue
    data=[np.loadtxt(p,delimiter=',',skiprows=1) for p in paths]
    n=min(map(len,data))//4
    m=np.array([d[-2*n:,1:].mean(axis=0) for d in data])
    with (here/(mode+'.csv')).open() as f:
        cpu=[float(r['cpu']) for r in csv.DictReader(f) if r['quarter']=='0']
    print(mode,'mean seconds',round(np.mean(cpu),2))
    print('name, mean, seed SE, columnar, empty')
    for key,v in zip('E q rho x y psi2 anis pairs'.split(),m.T):
        print(key,*(round(x,6) for x in (v.mean(),v.std(ddof=1)/np.sqrt(len(v)),v[::2].mean(),v[1::2].mean())))
    if mode!='path':
        totals={}
        for p in paths:
            row=next(line.split()[2:] for line in p.with_suffix('.txt').read_text().splitlines() if line.startswith('# cluster mirrors'))
            for k,v in zip(row[::2],row[1::2]):
                if k not in ('mirrors','searched'):totals[k]=totals.get(k,0)+int(v)
        print(totals)
