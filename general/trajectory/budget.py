"""Approximate CPU comparison using each chain's run-average time per sweep."""
from report import read
from pathlib import Path
import numpy as np

for start in (0,1):
    base=[r for r in read('matched.csv') if int(r['start'])==start and r['quarter']=='3']
    costs={r['seed']:float(r['cpu']) for r in read('replicate.csv')}
    rows=[]
    for r in base:
        k=r['seed']
        arr=np.loadtxt(Path(__file__).parent/'traces'/f'replicate_{k}.csv',delimiter=',',skiprows=1)
        cutoff=3000*float(r['cpu'])/costs[k]
        assert cutoff<=3000
        data=arr[(arr[:,0]>.75*cutoff)&(arr[:,0]<=cutoff)]
        rows.append([float(r['cpu']),cutoff,len(data),*data.mean(0)[[1,2,3,6]]])
    print('start',start,'CPU, estimated sweep cutoff, records, E, q, rho, psi2')
    print(np.round(rows,5))
    print('mean',np.mean(rows,0).round(5))
