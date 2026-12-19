from pathlib import Path
def model(kind,n):
    a=[]
    def term(t,c,*o):
        a.append(f'term {t} {c.real} {c.imag} {len(o)} '+' '.join(o))
    def add(name,c,*o):
        a.append(f'{name} {c} {len(o)} '+' '.join(o))
    def root(v): a.append('root '+' '.join(map(str,v)))
    if kind in ('ising','xxz','spin'):
        a+=['comp S '+('3' if kind=='spin' else '2')]*n
        if kind=='xxz':root([i%2 for i in range(n)])
        for i in range(n):
            j=i+1
            if kind=='ising':
                term('x',-.72,f'X {i}')
                if j<n:term('d',-1,f'Z {i}',f'Z {j}')
            else:
                if j<n:term('d',.8,f'Sz {i}',f'Sz {j}')
                if kind=='xxz':
                    add('conserve M',1,f'Sz {i}')
                    if j<n:
                        for u,v in [(i,j),(j,i)]:term('hop',-.5,f'Sp {u}',f'Sm {v}')
                else:
                    for t in ['Sp','Sm']:term('x',-.35,f'{t} {i}')
                    term('d',.25,f'Sz {i}',f'Sz {i}')
            add('obs order',(-1 if kind!='ising' else 1)**i/n,f'Sz {i}')
        add('obs local',1,'Sz 0','Sz 1')
    if kind=='bose':
        a+=['comp B 2']*n
        root([1]*n)
        for i in range(n):
            add('conserve N',1,f'nb {i}')
            term('d',.75,f'nb {i}',f'nb {i}')
            if i:
                for u,v in [(i,i-1),(i-1,i)]:term('hop',-.4,f'bd {u}',f'b {v}')
        add('obs order',1,'nb 0');add('obs local',1,'nb 0','nb 0')
    if kind=='jc':
        a+=['comp B 3']+['comp S 2']*n
        root([1]+[int(i%2) for i in range(n)])
        term('d',1,'nb 0');add('conserve N',1,'nb 0')
        for i in range(1,n+1):
            add('conserve N',1,f'Sz {i}')
            term('d',1.15,f'Sz {i}')
            term('g',-.38,'bd 0',f'Sm {i}');term('g',-.38,'b 0',f'Sp {i}')
        add('obs order',1,'nb 0');add('obs local',1,'Sz 1')
    if kind in ('fermi','flux'):
        a+=['comp F']*(2*n)
        root([i%2 for i in range(n)]+[1-i%2 for i in range(n)])
        for i in range(n):
            term('d',2,f'n {i}',f'n {n+i}')
            for u in (0,n):
                add(f'conserve N{u}',1,f'n {i+u}')
                if i or kind=='flux':
                    l,r=u+i,u+(i-1)%n
                    t=-.6 if i else -.3+.4j
                    term('hop',t,f'cd {l}',f'c {r}');term('hop',t.conjugate(),f'cd {r}',f'c {l}')
        add('obs order',1,'n 0');add('obs local',1,'n 0',f'n {n}')
    if kind=='gauge':
        a+=['comp S 2']*(2*n-1)
        for i in range(n):
            add(f'conserve G{i}',1,*[f'Z {j}' for j in range(max(0,2*i-1),min(2*n-1,2*i+2))])
            term('d',.2*(-1)**i,f'Z {2*i}')
            if i<n-1:
                term('d',.35,f'Z {2*i+1}')
                term('hop',-.7,*[f'X {2*i+j}' for j in range(3)])
        add('obs order',1,'Z 0');add('obs local',1,'Z 3')
    return '\n'.join(a)+'\n'
sizes=dict(ising=6,xxz=6,spin=4,bose=4,jc=5,fermi=4,gauge=4,flux=3)
if __name__=='__main__':
    Path('specs').mkdir(exist_ok=True)
    for k,n in list(sizes.items())+[('ising',10),('jc',10),('jc',20),('ising',32),('ising',16),('jc',40)]:
        Path(f'specs/{k}{n}').write_text(model(k,n))
