import subprocess,json,glob
from run import modes
print('model,beta,mode,seed,KiB')
for p in sorted(glob.glob('raw/*_1701.json')):
    cmd=json.load(open(p))['cmd']
    i=cmd.index('--root-series');del cmd[i:i+2]
    rss=subprocess.check_output(['./memory']+cmd,text=True)
    print(p[4:-5].replace('_',','),rss.strip(),sep=',')
