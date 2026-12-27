"""Run from general/ after make. Output one record per chain."""
import csv,os,sys,subprocess as sp,tempfile,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

opts=dict(base='',globalHB='--root_hb --root-every 20',
          block='--block_root_hb --root-width 4 --root-every 5',
          average='--root_average --root-spectators',worm='--supported-worm',
          bridge='--bridge 2',composite='--composite',
          weighted='--weighted-refresh --groups labels',euler='--euler-tour',
          pt='--pt-file ladder',hybrid='--supported-worm --block_root_hb --root-every 5 --bridge 2 --composite --weighted-refresh --groups labels --euler-tour --pt-file ladder')
def run(job):
    L,b,mode,seed,warm,sweeps=job
    n=L*L or 4
    start=seed%2
    with tempfile.TemporaryDirectory() as tmp:
        # Capture generator in a subprocess to avoid cross-thread stdout changes.
        for x in [.16,.22]:
            with open(Path(tmp)/str(x),'w') as f:
                sp.run([sys.executable,'diamond/model.py',str(L),str(x),str(start)],stdout=f,check=True)
        levels=[(.78*b,.16),(.62*b,.22),(.45*b,.22)] if not L else [(.92*b,.16),(.85*b,.16),(.8*b,.22)]
        (Path(tmp)/'ladder').write_text(''.join(f'{t} {x}\n' for t,x in levels))
        extra=opts[mode]
        if L: extra+=' --mix-every 20 --bridge-budget 50000 --pt-every 5 --pt-steps 80'
        if L and not warm and start:
            with open(Path(tmp)/'initial','w') as f:
                sp.run([sys.executable,'diamond/seed.py',str(L),str(b),str(seed)],stdout=f,check=True)
            extra+=' --initial-word initial'
        steps=80 if L else 40
        cmd=f'{Path("upmr").resolve()} --spec 0.16 --beta {b} --seed {seed} --therm {warm} --sweeps {sweeps} --steps {steps} --check {5000 if L else 1000} --mu 1 --bins 20 --state-series states {extra}'
        out=sp.check_output(cmd.split(),cwd=tmp,text=True)
        def val(key,default='nan'):
            match=re.search(key+r'\s+(\S+)',out)
            return float(match[1] if match else default)
        z=np.loadtxt(Path(tmp)/'states',ndmin=2)
        if z.size==0: raise ValueError(job)
        mono=z[:,2:2+n]; dim=z[:,2+n:]
        mag=mono.sum(1)-n/2+(dim==3).sum(1)-(dim==0).sum(1)
        density=(dim!=1).mean(1)
        psi=np.nan
        if L:
            j=np.arange(n)
            psi=sum(((dim[:,a::2]!=1)@((-1.)**(j if a==0 else j//L))/n)**2 for a in (0,1)).mean()
        counts=' '.join(re.findall(r'^# (?:subgroup |mix |roots | acc worm_).*',out,re.M))
        return [*job,start,val('RESULT E')/n,val('RESULT q'),np.mean(mag**2),density.mean(),psi,
                density[:len(z)//2].mean(),density[len(z)//2:].mean(),val('closed_frac'),
                val('cpu_ms_per_sweep'),val('tau_int_E'),val('max deviation'),val('target_roundtrips'),counts]
if __name__=='__main__':
    jobs=[(0,b,m,i,4000,20000) for b in (4,16) for i in range(1,7) for m in opts]
    if sys.argv[1:]==["repeat"]:
        jobs=[(0,b,m,i,8000,40000) for i in range(11,23) for b,m in [(16,"bridge"),(4,"composite"),(4,"euler")]]
    elif len(sys.argv)>1:
        jobs=[(4,int(sys.argv[1]),m,i,int(sys.argv[2]),int(sys.argv[3])) for i in range(1,int(sys.argv[4])+1) for m in ('base','hybrid')]
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('L beta mode seed warm sweeps start E q M2 rho psi2 first last closed cpu_ms tau check trips counters'.split())
    with ThreadPoolExecutor(max_workers=int(os.getenv('WORKERS','6'))) as pool:
        for row in pool.map(run,jobs):
            w.writerow(row);sys.stdout.flush()
