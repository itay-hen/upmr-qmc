"""Longer tests without time-series I/O. Retain every chain summary."""
import sys,os,re,time,subprocess as sp,random,multiprocessing as mp,json
from pathlib import Path
import numpy as np,pandas as pd
from run import modes
path=Path('repeat');path.mkdir(exist_ok=True)
def run(job):
    k,b,m,i=job
    name=path/('_'.join(map(str,job)))
    if name.exists():return
    steps=60000 if k=='jc40' else 100000
    cmd=['./upmr','--spec','specs/'+k,'--seed',str(i),'--beta',str(b),'--steps',str(2*sum(l.startswith('comp') for l in open('specs/'+k))+2),'--therm',str(steps//10),'--sweeps',str(steps),'--bins','50','--moves','basis,basislab,swap,pair,sep,reroot','--root-width','3','--measure-every','4','--root-every','4']+modes[m]
    t=time.perf_counter()
    log=sp.check_output(cmd,text=True)
    wall=time.perf_counter()-t
    name.write_text(json.dumps(dict(log=log,wall=wall,cmd=cmd)))
    print(name,wall,flush=True)
if __name__=='__main__':
    jobs=[(k,b,m,i) for k,b in [('gauge4',.5),('ising10',2),('jc20',2),('bose4',2),('jc40',4)] for m in ['base','A','B','C'] for i in range(310,316)]
    random.Random(442).shuffle(jobs)
    with mp.Pool(7) as pool:list(pool.imap_unordered(run,jobs))
    rows=[]
    for job in jobs:
        k,b,m,i=job
        v=json.loads((path/('_'.join(map(str,job)))).read_text())
        for o,x,y in re.findall(r'^RESULT +(\S+) +(\S+) +(\S+)',v['log'],re.M):
            if o in ['E','order','local','q']:rows.append([k,b,m,i,o,float(x),float(y)**2,v['wall']])
    z=pd.DataFrame(rows,columns='model beta mode seed obs mean v wall'.split())
    a=z.groupby(['model','beta','obs','mode']).agg(avg=('mean','mean'),between=('mean','var'),within=('v','mean'),wall=('wall','mean')).reset_index()
    for u in ['within','between']:
        a['cost']=a[u]*a.wall
        a[u+'_gain']=a.query('mode=="base"').set_index(['model','obs']).cost.reindex(a.set_index(['model','obs']).index).to_numpy()/a.cost.where(a.cost>1e-23)
    a.drop(columns='cost').to_csv('repeat.csv',index=False)
