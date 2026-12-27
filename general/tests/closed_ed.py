"""Host correction test. The proposal sees only the three shifts."""
from pathlib import Path
import os
import subprocess
import tempfile
import numpy as np

base=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as d:
    p=Path(d)
    (p/'host.cpp').write_text(r'''
#include "closed_proposal.hpp"
#include <cmath>
#include <cstdio>
#include <random>
double log_target(const pmr37::List& w) {
    double v=-std::lgamma(1.+w.size());
    const double couplings[]={.6,1.2,.8};
    for(int t:w) v+=std::log(couplings[t]);
    return v;
}
int main(){
    pmr37::Proposal engine({2,2},{{{0,1}},{{1,1}},{{0,1},{1,1}}});
    for(int seed=0;seed<10;seed++){
        std::mt19937_64 rng(seed+514);
        pmr37::List z(2),w;
        double q=0,p=0;
        for(int k=-2000;k<40000;k++){
            auto y=z, v=w;
            double r;
            if(engine.draw(y,v,rng(),r)){
                if(std::log(std::generate_canonical<double,53>(rng))<log_target(v)-log_target(w)+r){
                    z=y; w=v;
                }
            }
            if(k>=0){q+=w.size();p+=z[0];}
        }
        printf("%.12g %.12g\n",-q/40000,p/40000);
    }
}
''')
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-I',base,
                    p/'host.cpp',base/'closed_proposal.cpp','-o',p/'run'],check=True)
    a=np.fromstring(subprocess.check_output([p/'run'],text=True),sep=' ').reshape(10,2)
    x=np.array([[0.,1.],[1.,0.]])
    e=np.linalg.eigvalsh(-.6*np.kron(x,np.eye(2))-1.2*np.kron(np.eye(2),x)-.8*np.kron(x,x))
    w=np.exp(-e)
    target=np.array([w@e/w.sum(),.5])
    se=a.std(0,ddof=1)/np.sqrt(len(a))
    print('host E and P(bit 0) mean',a.mean(0),'ED',target,'SE',se)
    assert np.all(se>0) and np.all(abs(a.mean(0)-target)<6*se)
