"""Independent dense Pauli ED vs each kernel on a connected background.
Run after make. No SciPy or generated reference data needed.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import re
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
H = ROOT/'tests/models/tfim3.txt'
BETA = .85
BASE = 'basis,swap,pair,sub'
# The swap/pair/subcycle basis lets the order and label counts change even
# when the tested kernel preserves these invariants. Worm supplies its own.
CASES = {
    BASE: [], BASE+',basislab': [], BASE+',sep': [], BASE+',reroot': [],
    BASE+',reroot_hb': [], BASE+',reversal': [], BASE+',exchange': [],
    BASE+',refresh': [], BASE+',refresh,sep': ['--groups','relations','--draw','exact'],
    'basis,worm': [], 'basis,worm,rotate': [],
    'basislab,worm,rotate': ['--supported-worm'],
    BASE+',block': ['--block-verify'], 'timed': ['--path-hb'],
    'cluster': ['--path-hb','--path-cap','2','--cluster-hb'],
    'bridge': ['--bridge','2'], 'tour': ['--euler-tour'],
    'composite': ['--composite'], 'triangle': ['--split-join'],
    'weighted': ['--weighted-refresh','--groups','relations'],
    'v37': [], 'all': [],
}

def reference():
    pauli = dict(I=np.eye(2), X=np.array([[0,1],[1,0]]),
                 Y=np.array([[0,-1j],[1j,0]]), Z=np.diag([1,-1]))
    h = np.zeros((8,8),complex)
    for line in H.read_text().splitlines():
        t=line.split()
        if not t or t[0].startswith('#'):
            continue
        ops=dict(zip(map(int,t[1::2]),t[2::2]))
        term=1.
        for site in range(1,4):
            term=np.kron(term,pauli[ops.get(site,'I')])
        h+=float(t[0])*term
    e,u=np.linalg.eigh(h)
    p=np.exp(-BETA*(e-e[0]))
    p/=sum(p)
    return np.array([p@e,p@(e*e),np.diag(h).real@(abs(u)**2@p)])

def sample(task):
    index,name,seed=task
    moves=name if ',' in name or name in ['v37','all'] else BASE
    cmd=[ROOT/'upmr','--pauli',H,'--beta',str(BETA),'--seed',str(61000+100*index+seed),
         '--therm','1800','--sweeps','18000','--bins','36','--steps','12','--mu','0.65',
         '--check','271','--moves',moves]+CASES[name]
    out=subprocess.check_output(cmd,text=True)
    values=dict(re.findall(r'^RESULT\s+(\S+)\s+(\S+)',out,re.M))
    deviation=float(re.search(r'max deviation (\S+)',out)[1])
    assert deviation<1e-6, (name,deviation)
    if name=='all':
        assert 'path=0 cluster=0 bridge=0 split_join=0 composite=0 euler=0' in out
    if name=='v37':
        assert 'path=1 cluster=1 bridge=2 split_join=1 composite=1 euler=1' in out
        assert ' refresh block\n' in out
    return np.array([float(values[k]) for k in ('E','E2','Ediag')]),out

def main():
    target=reference()
    print('ED for E, E² and diagonal energy',target,flush=True)
    accepted=set()
    changed=set()
    with ThreadPoolExecutor(min(4,os.cpu_count() or 1)) as pool:
        for i,name in enumerate(CASES):
            draws=list(pool.map(sample,[(i,name,k) for k in range(8)]))
            x=np.stack([v for v,_ in draws])
            se=x.std(0,ddof=1)/np.sqrt(len(x))
            delta=x.mean(0)-target
            print(name,'mean',x.mean(0).round(5),'SE',se.round(5),'z',(delta/se).round(2),flush=True)
            assert np.all(se>0) and np.all(abs(delta)<6*se), (name,delta,se)
            for _,out in draws:
                for key,n in re.findall(r'#\s+acc\s+(\w+)\s+(\d+)/',out):
                    if int(n)>0:
                        accepted.add(key)
                for key,n in re.findall(r'# mix (\w+) \d+ (\d+)',out):
                    if int(n)>0:
                        changed.add(key)
                if re.search(r'# path .* orders [1-9]',out):
                    changed.add('timed')
                if re.search(r'# cluster .* changed [1-9]',out):
                    changed.add('cluster')
    required=set('basis basis_lab swap pair_ins pair_del sep_ins sep_del subcycle reroot reroot_hb reversal exch_eq exch_opp worm_app worm_ret rot_adv rot_ret refresh block'.split())
    assert not required-accepted, required-accepted
    extra=set('timed cluster bridge euler composite split_join weighted'.split())
    assert not extra-changed, extra-changed
    print('Verified accepted word moves and changes in all additional kernels.')

if __name__=='__main__':
    main()
