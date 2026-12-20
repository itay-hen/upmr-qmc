"""Reuse the pre-existing two-start benchmark and record subgroup counters."""
import sys,csv,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path('diamond').resolve()))
import bench
bench.opts['sg4']='--subgroup-hb --subgroup-cap 4 --subgroup-every 20'
bench.opts['sg8']='--subgroup-hb --subgroup-cap 8 --subgroup-every 20'
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('L beta mode seed warm sweeps start E q M2 rho psi2 first last closed cpu_ms tau check trips counters'.split())
    jobs=[(4,64,m,i,0,1600) for m in ('sg4','base') for i in [1,3,5,2,4,6]]
    if sys.argv[1:]==["short"]:
        jobs=[(4,64,m,i,0,400) for m in ("sg8","sg4") for i in [1,3,5,2,4,6]]
    with ThreadPoolExecutor(max_workers=int(os.getenv('WORKERS','6'))) as pool:
        for row in pool.map(bench.run,jobs):
            w.writerow(row);sys.stdout.flush()
