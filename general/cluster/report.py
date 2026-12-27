import sys,csv
import numpy as np
from pathlib import Path
def read(name):
    return list(csv.DictReader((Path(__file__).parent/name).open()))
def group(rows,keys):
    def key(a):return tuple(a[k] for k in keys)
    for k in dict.fromkeys(map(key,rows)):
        yield k,[a for a in rows if key(a)==k]
def values(rows,key):
    return np.array([float(a[key]) for a in rows])
if __name__=='__main__':
    for inp in sys.argv[1:]:
        rows=read(inp)
        if not rows:continue
        print(inp, 'max check',max(values(rows,'check')))
        if 'model' in rows[0]:
            for k,rr in group(rows,['model','beta','cluster']):
                x=values(rr,'E'); se=x.std(ddof=1)/np.sqrt(len(x))
                print(k,len(x),round(x.mean(),5),round(se,5),round((x.mean()-float(rr[0]['exact']))/se,2),*(round(values(rr,c).mean(),4) for c in ['tau','cpu_ms','closed']))
        else:
            for k,rr in group(rows,['mode','start']):
                print(k)
                for j,t in group(rr,['quarter']):
                    print(j,len(t),*(round(values(t,c).mean(),5) for c in ['q','E','rho','x','y','psi2','cpu']))
                    if j==('3',):print('individual',np.round(values(t,'psi2'),4))
