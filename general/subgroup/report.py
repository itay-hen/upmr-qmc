import csv
from pathlib import Path
import numpy as np
here=Path(__file__).parent
def report(file,keys,cols):
    rows=list(csv.DictReader((here/file).open()))
    print(file,' '.join(keys),'E(SE)',' '.join(cols))
    for key in dict.fromkeys(tuple(a[k] for k in keys) for a in rows):
        group=[a for a in rows if tuple(a[k] for k in keys)==key]
        def values(k): return np.array([float(a[k]) for a in group])
        x=values('E')
        se=x.std(ddof=1)/np.sqrt(len(x))
        print(*key,len(x),f'{x.mean():.6f}({se:.6f})',*(f'{values(c).mean():.6g}' for c in cols))
    if rows: print('largest check',max(float(a['check']) for a in rows))
report('survey.csv',['model','beta','cap'],'exact sign cpu_ms tau calls changed orders abs_dq'.split())
report('periodic.csv',['mode','start'],'rho psi2 q first last cpu_ms'.split())
report('short.csv',['mode','start'],'rho psi2 q first last cpu_ms'.split())
import re
for file in ['periodic.csv','short.csv']:
    rows=list(csv.DictReader((here/file).open()))
    for mode in sorted(set(a['mode'] for a in rows)-{'base'}):
        for start in ['0','1']:
            group=[a for a in rows if a['mode']==mode and a['start']==start]
            print(file,mode,start,{k:sum(int(re.search(r'\b'+k+r' (\d+)',a['counters'])[1]) for a in group)
                                  for k in 'calls changed roots orders abs_dq layers'.split()})
