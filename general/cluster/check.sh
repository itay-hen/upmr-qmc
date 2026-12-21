#!/bin/sh
# Run from general/. Keep test binaries and scratch output outside the checkout.
set -eu
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
${CXX:-g++} -O2 -std=c++17 cluster/test.cpp -o "$d/testcluster"
"$d/testcluster"
"$d/testcluster" spectator
${CXX:-g++} -O2 -std=c++17 cluster/discovery.cpp -o "$d/discovery"
"$d/discovery"
./upmr --spec cluster/rigid.spec --beta 2 --therm 1000 --sweeps 30000 --steps 8 --bins 100 --path-hb --cluster-hb --seed 994 --check 100 >"$d/rigid"
./upmr --spec trajectory/signed.spec --beta 1.25 --therm 500 --sweeps 60000 --steps 8 --bins 100 --path-hb --cluster-hb --seed 739 --check 100 >"$d/sign"
python - "$d" <<'PY'
from pathlib import Path
import sys,numpy as np
x=np.array([[0,1],[1,0]])
z=np.diag([-1,1])
i=np.eye(2)
def k(a,b,c):return np.kron(np.kron(a,b),c)
e=np.linalg.eigvalsh(-.6*k(x,i,i)-.9*k(x,x,i)-.4*k(i,x,x)+.7*k(z,i,z)-.2*k(i,z,i))
energy=e@np.exp(-2*e)/np.exp(-2*e).sum()
d=.21*np.kron(z,i)-.13*np.kron(i,z)
o=.8*np.kron(x,i)+.7*np.kron(i,x)+.55*np.kron(x,x)
def part(h):return np.exp(-1.25*np.linalg.eigvalsh(h)).sum()
for file,key,exact in [('rigid','E',energy),('sign','sign',part(d+o)/part(d-o))]:
    lines=(Path(sys.argv[1])/file).read_text().splitlines()
    if file=='rigid': assert any('pinned events' in line for line in lines)
    val,err=map(float,next(line.split()[2:] for line in lines if line.startswith('RESULT '+key+' ')))
    dev=float(next(line.split()[-1] for line in lines if line.startswith('# check:')))
    print(file,key,val,err,exact,'check',dev)
    assert abs(val-exact)<6*err and dev<1e-10
PY
