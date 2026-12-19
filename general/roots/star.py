import sys,math,subprocess
from pathlib import Path
from scipy.integrate import quad
import numpy as np
def star(n,unique):
    p=Path(f'specs/star{n}_{unique}')
    with p.open('w') as f:
        f.write('comp S 2\n'*(n+1)+'term x -1 0 1 X 0\nobs bond 1 2 Z 0 Z 1\n')
        for i in range(1,n+1):
            v=2.**(-i) if unique else .125
            f.write(f'term d {-v} 0 2 Z 0 Z {i}\n')
    return str(p)
def ref(n):
    # Independent simplex quadrature, total duration of the middle state is t.
    beta=1.2
    m=np.arange(-n,n+1,2)
    weights=np.array([math.comb(n,j) for j in range(n+1)],float)
    z=lambda t:weights*np.exp(.125*beta*m*(1-2*t))*(1-t)
    vals=[quad(lambda t:np.sum(z(t)*f(t)),0,1,epsrel=1e-12)[0] for f in
          [lambda t:1,lambda t:-2/beta-.125*m*(1-2*t),lambda t:m/n]]
    return np.array(vals[1:])/vals[0]
if __name__=='__main__':
    args=[star(n,0) for n in (4,8,16,32,64,128)]+[star(n,1) for n in (8,12,16)]
    print('spec success arcs profiles ms E bond max_error')
    for line in subprocess.check_output(['./star']+args,text=True).splitlines():
        name,ok,arcs,num,ms,e,b=line.split()
        n,d=map(int,name.split('star')[1].split('_'))
        if d:print(line,'-');continue
        err=np.max(abs(ref(n)-[float(e),float(b)]))
        assert err<1e-10 and int(num)==n+1
        print(line,err)
