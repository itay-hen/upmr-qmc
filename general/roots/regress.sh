#!/bin/bash
set -eu
# Run from general/
make
python3 roots/models.py
g++ -O2 -std=c++17 roots/audit.cpp -o audit
g++ -O3 -std=c++17 roots/stress.cpp -o stress
models=(specs/{ising6,xxz6,bose4,jc5,spin4,fermi4,gauge4,flux3,cancel,mixed})
./audit "${models[@]}" >audit.log
./stress "${models[@]}" >draw.log
for k in gbh dds opitz; do
    ./upmr --kernel "$k" --spec specs/mixed --root_average --root_hb --block_root_hb --corr occ:occ --tau 0,0.5 --chi occ:occ --fidsus occ --corr-every 3 --check 10 --therm 500 --sweeps 2000 --seed 21 > "test-$k.log"
    grep -E '^# (check:|roots)' "test-$k.log"
    ! grep -Ei '^RESULT .* (nan|-?inf)' "test-$k.log" || exit 1
done
./upmr --spec specs/ising6 --root-budget 1 --root_average --root_hb --sweeps 100 --therm 100 | grep '# roots .*skipped [1-9]'
