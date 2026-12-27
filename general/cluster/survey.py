"""Run from general. Path versus path plus one cluster draw per interval."""
import csv,sys,os,re,subprocess as sp,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from itertools import product
import numpy as np
sys.path.insert(0,str(Path('diamond').resolve()))
from model import generate
from contextlib import redirect_stdout

def toy(kind):
    # Independent dense matrix construction for ED.
    if kind=='ising':
        n=6
        z=np.diag([-1.,1.]); x=np.array([[0.,1.],[1.,0.]])
        mats={'Z':z,'X':x}
        terms=[(-.8,[('Z',i),('Z',(i+1)%n)]) for i in range(n)]
        terms.extend((-.9,[('X',i)]) for i in range(n))
        comp='S 2'
    elif kind=='boson':
        n=3
        up=np.diag(np.sqrt([1.,2.]),-1)
        mats={'bd':up,'b':up.T,'nb':up@up.T}
        terms=[]
        for i in range(n):
            terms.extend([(.6,[('nb',i),('nb',i)]),(-.85,[('nb',i)]),
                          (-.23,[('bd',i)]),(-.23,[('b',i)])])
            j=(i+1)%n
            terms.extend([(-.28,[('bd',i),('b',j)]),(-.28,[('bd',j),('b',i)])])
        comp='B 2'
    else:
        # Nearest-neighbor open chain has positive bare hopping matrix elements.
        n=6
        up=np.diag([1.],-1)
        mats={'cd':up,'c':up.T,'n':up@up.T}
        terms=[]
        for i in range(n-1):
            terms.extend([(-.8,[('cd',i),('c',i+1)]),(-.8,[('cd',i+1),('c',i)]),
                          (1.3,[('n',i),('n',i+1)])])
        comp='F'
    lines=['comp '+comp]*n
    if comp=='F': lines+=['canonical 1','root 0 1 0 1 0 1']
    d=len(next(iter(mats.values())))
    H=np.zeros((d**n,d**n))
    for v,ops in terms:
        lines.append('term h %g 0 %d '%(v,len(ops))+' '.join(f'{op} {i}' for op,i in ops))
        a=[np.eye(d) for _ in range(n)]
        for op,i in ops: a[i]=a[i]@mats[op]
        t=np.array([[v]])
        for b in a: t=np.kron(t,b)
        H+=t
    if comp=='F':
        ix=[i for i in range(2**n) if i.bit_count()==3]
        H=H[np.ix_(ix,ix)]
    eig=np.linalg.eigvalsh(H)
    return '\n'.join(lines)+'\n',eig

def run(job):
    name,beta,seed,cap,every,ref,spec,enabled=job
    sweeps=12000
    cmd=['./upmr','--spec',spec,'--beta',str(beta),'--steps','40','--sweeps',str(sweeps),
         '--therm','2500','--bins','40','--mu','1','--seed',str(seed),'--check','1000']
    if cap: cmd+=['--path-hb','--path-cap',str(cap),'--path-every',str(every)]
    if enabled: cmd.append("--cluster-hb")
    out=sp.check_output(cmd,text=True)
    def read(x,default='0'):
        k=re.search(x+r'\s+(\S+)',out)
        return float(k[1] if k else default)
    norm=4 if name=='diamond' else 1
    result=[name,beta,seed,enabled,cap,every,ref/norm,read('RESULT E')/norm]
    result.extend(read(k) for k in ['RESULT sign','RESULT q','closed_frac','cpu_ms_per_sweep','tau_int_E','max deviation'])
    meta=next((x.split()[2:] for x in out.splitlines() if x.startswith('# path ')),[])
    counts=dict(zip(meta[::2],meta[1::2]))
    return result+[counts.get(k,0) for k in 'blocks largest calls roots orders jumps grids skipped lifts'.split()]

if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('model beta seed cluster cap interval exact E sign q closed cpu_ms tau check blocks largest calls roots orders jumps grids skipped lifts'.split())
    with tempfile.TemporaryDirectory() as tmp:
        jobs=[]
        for name,beta,cap,every in [('ising',2,4,5),('fermion',3,4,5),('boson',2,9,5),
                                    ('diamond',4,16,2),('diamond',16,16,2)]:
            if os.getenv('ONLY') and os.environ['ONLY']!=name: continue
            spec=str(Path(tmp)/name)
            if name=='diamond':
                with open(spec,'w') as f, redirect_stdout(f): generate(0,.16,0)
                # See diamond/exact.py
                ref=4*{4:-.076311954247474,16:-.169352481231614}[beta]
            else:
                text,e=toy(name)
                Path(spec).write_text(text)
                weights=np.exp(-beta*e)
                ref=(weights@e)/weights.sum()
            for seed in range(int(os.getenv('FIRST','1')),int(os.getenv('FIRST','1'))+int(os.getenv('SEEDS','6'))):
                for c in ([1] if os.getenv('EXTRA') else [0,1]): jobs.append((name,beta,seed,cap,every,ref,spec,c))
        with ThreadPoolExecutor(max_workers=int(os.getenv('WORKERS','4'))) as pool:
            for row in pool.map(run,jobs):w.writerow(row);sys.stdout.flush()
