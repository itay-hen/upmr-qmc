import os,sys,time,random,subprocess as sp,json,gzip,multiprocessing as mp,resource
from pathlib import Path
from models import sizes
raw=Path('raw');raw.mkdir(exist_ok=True)
modes={'base':[],'A':['--root_hb'],'B':['--root_average'],'C':['--root_hb','--root_average'],'block':['--block_root_hb'],'both':['--block_root_hb','--root_average']}
modes.update(specA=['--block_root_hb','--root-spectators'],specB=['--root_average','--root-spectators'])
def run(job):
    model,beta,mode,seed=job
    name=raw/('_'.join(map(str,job)))
    if Path(str(name)+'.json').exists():return
    steps=10000 if model in ('ising16','ising32','jc40') else 100000 if model=='flux3' else int(os.getenv('STEPS','20000'))
    cmd=['./upmr','--spec','specs/'+model,'--beta',str(beta),'--seed',str(seed),'--therm',str(steps//10),'--sweeps',str(steps),'--bins','100','--steps',str(2*sum(l.startswith('comp') for l in open('specs/'+model))+2),'--moves','basis,basislab,swap,pair,sep,reroot'+(',sub,worm' if model=='flux3' else ''),'--root-width','3','--root-every','4','--measure-every','4','--check','5000','--root-series',str(name)]+modes[mode]+(['--mu','0.04'] if model=='flux3' else [])
    start=time.perf_counter()
    with open(str(name)+'.log','w') as f:
        p=sp.Popen(cmd,stdout=f,stderr=sp.STDOUT)
        _,rc,usage=os.wait4(p.pid,0);p.returncode=os.waitstatus_to_exitcode(rc)
    wall=time.perf_counter()-start
    if rc:raise Exception(str(name))
    with gzip.open(str(name)+'.gz','wb',compresslevel=2) as f:f.write(name.read_bytes())
    name.unlink()
    Path(str(name)+'.json').write_text(json.dumps(dict(cmd=cmd,wall=wall,cpu=usage.ru_stime+usage.ru_utime,rss=usage.ru_maxrss)))
    print(name,round(wall,3),flush=True)
if __name__=='__main__':
    jobs=[(k+str(n),b,m,1701+i) for k,n in sizes.items() for b in [.5,2] for m in list(modes)[:6] for i in range(4)]
    jobs += [(k,b,m,1701+i) for k in ['jc10','jc20','ising10'] for b in [.5,2] for m in list(modes)[:6] for i in range(4)]
    jobs += [(k,b,m,1701+i) for k in ['ising16','ising32','jc40'] for b in [.5,2,4] for m in ['base','specA','specB','block'] for i in range(4)]
    random.Random(789).shuffle(jobs)
    with mp.Pool(7) as pool: list(pool.imap_unordered(run,jobs))
