"""Transient tests, including the initialization, with matched random seeds."""
import sys,csv,os,tempfile,re,subprocess as sp
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np

def run(job):
    mode,seed,n,steps,blocks,thin,beta,slack=job
    with tempfile.TemporaryDirectory() as tmp:
        start=seed%2
        for f,script,args in [('model','model',[4,.16,start]),('initial','seed',[4,beta,seed])]:
            with open(Path(tmp)/f,'w') as out:
                sp.run([sys.executable,'diamond/'+script+'.py',*map(str,args)],stdout=out,check=True)
        cmd=f'{Path("upmr").resolve()} --beta {beta} --spec model --therm 0 --sweeps {n} --bins 10 --steps {steps} --mu 1 --state-series states --root-series series --measure-every {thin} --seed {seed} --check {max(steps*50,100)}'
        if start: cmd+=' --initial-word initial'
        if blocks: cmd+=f' --path-hb --path-cap 16 --path-steps {blocks} --path-slack {slack}'
        if mode in ('cluster','global','repeat','confirm'): cmd+=' --cluster-hb --cluster-steps '+os.getenv('COUNT','1')+(' --cluster-global' if mode=='global' else '')
        out=sp.check_output(cmd.split(),cwd=tmp,text=True)
        s=np.loadtxt(Path(tmp)/'states',ndmin=2)
        e=np.loadtxt(Path(tmp)/'series',skiprows=1,ndmin=2)[:,3]/16
        def val(key):
            r=re.search(key+r'\s+(\S+)',out)
            return float(r[1]) if r else 0.
        d=s[:,18:]; j=np.arange(16); occ=(d!=1)
        a=occ[:,::2]@((-1.)**j)/16
        b=occ[:,1::2]@((-1.)**(j//4))/16
        rho=occ.mean(1)
        cpu=val('cpu_ms_per_sweep')/1000*n
        h,v=occ[:,::2].astype(int),occ[:,1::2].astype(int)
        counts=np.stack([h[:,::2].sum(1),h[:,1::2].sum(1),v[:,j//4%2==0].sum(1),v[:,j//4%2==1].sum(1)],axis=1)
        anis=counts.var(axis=1)/16
        deg=h+v+h[:,j//4*4+(j+3)%4]+v[:,(j-4)%16]
        pairs=(deg*(deg-1)).sum(1)/32
        arr=np.array([s[:,0],e,s[:,1],rho,a,b,a*a+b*b,anis,pairs]).T
        if os.getenv("SAVE"):
            target=Path(os.environ["SAVE"])
            target.mkdir(exist_ok=True)
            np.savetxt(target/f'{mode}_{seed}.csv',arr,delimiter=',',header="sweep,E,q,rho,x,y,psi2,anis,pairs",comments='',fmt='%.10g')
            (target/f'{mode}_{seed}.txt').write_text(out)
        rows=[]
        for i,g in enumerate(np.array_split(arr,4)):
            rows.append([*job,start,cpu,val('max deviation'),val('calls'),val('orders'),val('jumps'),i,len(g),*g.mean(0),*g[:,4:6].std(0)])
        return rows
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('mode seed n steps blocks thin beta slack start cpu check calls orders jumps quarter visits sweep E q rho x y psi2 anis pairs sdx sdy'.split())
    configs=[('base',400,80,0,4,64,1),('path',400,1,16,4,64,1)]
    if len(sys.argv)>1: configs=[(sys.argv[1],*map(int,sys.argv[2:7]),float(sys.argv[7]))]
    jobs=[(m,i,*args) for m,*args in configs for i in range(int(os.getenv("FIRST","1")),int(os.getenv("FIRST","1"))+int(os.getenv("CHAINS","6")))]
    with ThreadPoolExecutor(max_workers=int(os.getenv('WORKERS','6'))) as pool:
        for rows in pool.map(run,jobs):w.writerows(rows);sys.stdout.flush()
