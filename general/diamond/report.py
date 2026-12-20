import numpy as np
import csv,re
from pathlib import Path
here=Path(__file__).parent
rows=list(csv.DictReader((here/'open.csv').open()))
assert len(rows)==132
for beta,e,m in [(4,-.076311954247474,.510430035),(16,-.169352481231614,.038422656)]:
    print(beta,'mode E se zE M2 se zM ms tau cpu*MSE changes')
    for mode in dict.fromkeys(a['mode'] for a in rows):
        r=[a for a in rows if a['mode']==mode and int(a['beta'])==beta]
        def data(k): return np.array([float(a[k]) for a in r])
        def stats(k,x):
            v=data(k); se=v.std(ddof=1)/np.sqrt(len(v))
            return f'{v.mean():.5f} {se:.5f} {(v.mean()-x)/se:5.1f}'
        key=dict(globalHB='changed',block='changed',average='averages',worm='worm_app',pt='swap0 [0-9]+',hybrid='swap0 [0-9]+').get(mode,mode+' [0-9]+')
        ch=sum(int(v) for a in r for v in re.findall(key+r'\s+(\d+)',a['counters']))
        cost=data('cpu_ms').mean()*np.mean((data('E')-e)**2)
        print(f"{mode:10}",stats('E',e),stats('M2',m),f"{data('cpu_ms').mean():.3f} {data('tau').mean():.1f} {cost:.2g} {ch}")
print('max check',max(float(a['check']) for a in rows))
for f in ['repeat','cold','starts','long']:
    more=list(csv.DictReader((here/(f+'.csv')).open()))
    for key in sorted(set((a['mode'],a['start'] if a['L']!='0' else '-') for a in more)):
        group=[a for a in more if a['mode']==key[0] and (a['start']==key[1] or key[1]=='-')]
        print(f,*key,len(group),end=' ')
        for name in ('E','M2','rho','psi2','q','trips'):
            v=np.array([float(a[name]) for a in group])
            if np.isfinite(v).all():
                print(f'{name} {v.mean():.6f} +/- {v.std(ddof=1)/np.sqrt(len(v)):.6f}',end=' ')
        print()
for start in ['0','1']:
    group=[a for a in more if a['mode']=='hybrid' and a['start']==start]
    for move in ['bridge','composite','weighted','euler','swap0']:
        pairs=[re.search('mix '+move+r' (\d+) (\d+)',a['counters']).groups() for a in group]
        print('long hybrid',start,move,'attempts,changes',np.array(pairs,int).sum(axis=0))
