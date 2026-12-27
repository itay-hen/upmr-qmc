"""Print a dressed diamond spec. L=0 is the open 12-spin plaquette."""
import sys
from math import sqrt

def generate(L=0,x=.16,start=0):
    assert L==0 or (L>=4 and L%2==0)
    r=1.7
    d=sqrt(r*r/4+x*x)
    p=(1+r/2/d)/2
    n=L*L or 4
    edges=[(0,1),(0,2),(1,3),(2,3)] if not L else [
        (i,j) for i in range(n) for j in (i//L*L+(i+1)%L,(i+L)%n)]
    z=[(i%(L or 2)+i//(L or 2))%2 for i in range(n)]+[1]*len(edges)
    if start:
        for j,(a,b) in enumerate(edges,n):
            if (b==a+1 and a%2==0):
                z[a]=z[b]=1
                z[j]=0
    for k in range(len(z)):
        print('comp S',2 if k<n else 4)
    print('root',*z)
    for j,pair in enumerate(edges,n):
        for b,e in enumerate([r,r/2-d,r/2+d,r]):
            print('term diag',e,0,1,f'K:{b}:{b}',j)
        for i in pair:
            for b,m in [(0,-1),(3,1)]:
                print('term diag',m,0,2,'Sz',i,f'K:{b}:{b}',j)
            for b,w in [(1,1-p),(2,p)]:
                for u,v in [(0,b),(b,3)]:
                    print('term flip',-sqrt(w/2),0,2,'Sp',i,f'K:{u}:{v}',j)
                    print('term flip',-sqrt(w/2),0,2,'Sm',i,f'K:{v}:{u}',j)

if __name__=='__main__':
    generate(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
