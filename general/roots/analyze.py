import json, re, sys,itertools
import numpy as np,pandas as pd
from scipy.stats import rankdata,norm
from pathlib import Path
sys.path.insert(0,'tests')
import ed, reference
from models import sizes
def split(x):
    a=x.reshape(2*len(x),-1)
    def rhat(y):
        z=norm.ppf((rankdata(y).reshape(y.shape)-.375)/(y.size+.25))
        w=z.var(axis=1,ddof=1).mean()
        return np.sqrt(1-1/z.shape[1]+z.mean(axis=1).var(ddof=1)/w) if w else (1 if np.ptp(y)==0 else np.inf)
    return max(rhat(a),rhat(abs(a-np.median(a))))
def tau(x):
    n=x.shape[1]
    y=np.fft.rfft(x-x.mean(axis=1,keepdims=True),n=2*n)
    c=np.fft.irfft(abs(y)**2).mean(axis=0)[:n]
    if c[0]<=0:return np.nan
    g=np.minimum.accumulate(c.reshape(-1,2).sum(axis=1)/c[0])
    return max(.01,g[g>0].sum()-.5)
batches={};rows=[]; details=[]; refs={}; baseline={}
files=sorted(Path('raw').glob('*.json'))
for key,items in itertools.groupby(files,key=lambda p:p.stem.rsplit('_',1)[0]):
    k,b,mode=key.split('_'); paths=list(items)
    if len(paths)<4:continue
    if (k,b) not in refs:
        ref={}
        if k in [u+str(v) for u,v in sizes.items()]:
            ref=ed.thermal(ed.load_spec('specs/'+k),float(b))
        for prefix,fn in [('ising',reference.ising),('jc',reference.jc)]:
            if k.startswith(prefix):
                other=fn(int(k[len(prefix):]),float(b))
                for key2,val in other.items():
                    if key2 in ref: assert abs(val-ref[key2])<1e-8,(key2,val,ref[key2])
                    else:ref[key2]=val
        refs[k,b]=ref
    masks=[]; visits=0; traces=[];walls=[];cpus=[];mem=[]
    for p in paths:
        m=json.loads(p.read_text());walls.append(m['wall']);cpus.append(m['cpu']);mem.append(m['rss'])
        f=pd.read_csv(p.with_suffix('.gz'),sep=' ')
        sweeps=f.sweep.to_numpy();visits+=len(f)
        if k=='flux3': f=f.set_index('sweep').reindex(range(1,100001,4),fill_value=0)
        masks.append(f.sign.notna().to_numpy() if k!="flux3" else np.isin(f.index.to_numpy(),sweeps))
        traces.append(f[['sign','E','order','local','q','Ediag']].to_numpy())
        log=p.with_suffix('.log').read_text()
        a=dict(run=p.stem,wall=m['wall'],cpu=m['cpu'],rss=m['rss'])
        for move,x,y in re.findall(r'acc +(\w+) +(\d+)/(\d+)',log):
            a[move+'_acc']=int(x);a[move+'_att']=int(y)
        line=re.search('# roots (.*)',log)
        if line:
            s=line.group(1).split();a.update({j:int(v) for j,v in zip(s[::2],s[1::2])})
        a['check']=float(re.search('max deviation (.*)',log).group(1))
        details.append(a)
    z=np.stack(traces); sign=z[:,:,0]; N=sign.size
    for j,obs in enumerate(['sign','E','order','local','q','Ediag']):
        v=z[:,:,j]; mu=v.mean()/sign.mean() if j else sign.sum()/visits
        x=(v-mu*sign)/sign.mean() if j else (v-mu*np.stack(masks))*N/visits
        var=x.var(ddof=1);t=tau(x);rh=split(x)
        # Equal-length non-overlapping batches, plus independent chain check.
        bm=x.reshape(-1,500).mean(axis=1)
        batches[k,b,mode,obs]=bm
        se=bm.std(ddof=1)/np.sqrt(len(bm))
        chainse=x.mean(axis=1).std(ddof=1)/np.sqrt(len(x))
        edval=refs[k,b].get(obs,np.nan)
        rows.append(dict(model=k,beta=float(b),mode=mode,obs=obs,n=N,mean=mu,sign=sign.sum()/visits,ed=edval,z=(mu-edval)/se if se>1e-12 else np.nan,se=se,chainse=chainse,tau=t,rhat=rh,var=var,ess_s=N/(2*t*sum(walls)) if var>1e-24 else np.nan,wall=sum(walls),cpu=sum(cpus),rss=max(mem),cost=sum(walls)*(se/.01)**2,cpu_cost=sum(cpus)*(se/.01)**2))
df=pd.DataFrame(rows)
cols=['model','beta','obs']
for h in ['cost','cpu_cost','var']:
    vals=df[df['mode']=='base'].set_index(cols)[h]
    df[h+'_gain']=vals.reindex(df.set_index(cols).index).to_numpy()/df[h].where(df[h]>1e-23)
rng=np.random.default_rng(817)
for idx,row in df.iterrows():
    if not np.isfinite(row.cost_gain) or row['mode']=='base':continue
    k,b,mode,obs=row.model,str(row.beta).replace('.0',''),row['mode'],row.obs
    a=batches[k,b,'base',obs]; c=batches[k,b,mode,obs]
    i=rng.integers(0,len(a),(1500,len(a)))
    j=i if mode in ('B','specB') else rng.integers(0,len(a),i.shape)
    ratio=(a[i].var(axis=1)/a.var())/(c[j].var(axis=1)/c.var())
    df.loc[idx,['gain_lo','gain_hi']]=row.cost_gain*np.quantile(ratio,[.025,.975])
df.to_csv('summary.csv' ,index=False);pd.DataFrame(details).to_csv('chains.csv',index=False)
print(df.nlargest(6,'rhat')[['model','beta','mode','obs','rhat','z']])
print(df.loc[df.z.abs().nlargest(6).index,['model','beta','mode','obs','rhat','z']])
print(df.query('obs=="local"').pivot_table(index=['model','beta'],columns='mode',values='cost_gain').round(2))
