#!/usr/bin/env python3
"""Write the L x L periodic transverse-field Ising spec used in flip/README.md: tfim.py L [Gamma]"""
import sys
L = int(sys.argv[1]); G = float(sys.argv[2]) if len(sys.argv) > 2 else 3.045
for i in range(L * L): print('comp S 2')
for x in range(L):
    for y in range(L):
        i = x * L + y
        for j in sorted({((x + 1) % L) * L + y, x * L + (y + 1) % L} - {i}): print(f'term zz -1 0 2 Z {i} Z {j}')
        print(f'term x {-G} 0 1 X {i}')
for i in range(L * L): print(f'obs M 1 1 Z {i}')
