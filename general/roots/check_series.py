"""Verify common-seed word length and visit schedule on the positive panel."""
import gzip
from pathlib import Path
import numpy as np
pairs=0
for path in sorted(Path('raw').glob('*.gz')):
    k,b,m,i=path.stem.split('_')
    if m not in ['B','C','both','specB'] or k=='flux3':continue
    orig={'B':'base','C':'A','both':'block','specB':'base'}[m]
    def read(p):
        with gzip.open(p,'rt') as f:
            header=next(f).split()
            return np.loadtxt(f,usecols=(0,header.index('q')))
    x=read(path);y=read(path.with_name(f'{k}_{b}_{orig}_{i}.gz'))
    assert np.allclose(x,y,rtol=1e-12,atol=1e-12),path
    pairs+=1
print(pairs,'paired traces agree in q and sweep index')
