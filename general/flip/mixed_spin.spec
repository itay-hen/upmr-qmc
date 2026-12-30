# tests/models/mixed.spec plus a two-level spin 4 coupled to the fermion and boson densities
comp F
comp F
comp S 3
comp B 2
term hop 0.6 0.3 2 cd 0 c 1
term hop 0.6 -0.3 2 cd 1 c 0
term U 1.2 0 2 n 0 n 1
term mu -0.4 0 1 n 0
term mu -0.2 0 1 n 1
term D 0.5 0 2 Sz 2 Sz 2
term sx 0.35 0 1 Sp 2
term sx 0.35 0 1 Sm 2
term w 0.8 0 1 nb 3
term g 0.3 0 2 bd 3 Sz 2
term g 0.3 0 2 b 3 Sz 2
term fb 0.25 0 3 cd 0 c 1 bd 3
term fb 0.25 0 3 cd 1 c 0 b 3
term k 0.2 0 2 Sp 2 Sp 2
term k 0.2 0 2 Sm 2 Sm 2
obs n0 1 1 n 0
obs sz 1 1 Sz 2
obs hopx 1 2 cd 0 c 1
obs hopx 1 2 cd 1 c 0
obs x 1 1 bd 3
obs x 1 1 b 3
obs SxSx 1 2 Sp 2 Sp 2
obs SxSx 1 2 Sm 2 Sm 2
obs SxSx 1 2 Sp 2 Sm 2
obs SxSx 1 2 Sm 2 Sp 2
obs two 1 3 cd 0 c 1 Sp 2
obs two 1 3 cd 1 c 0 Sm 2
comp S 2
term fz 0.5 0 2 n 0 Z 4
term bz 0.3 0 2 nb 3 Z 4
term hz 0.2 0 1 Z 4
term gx -0.7 0 1 X 4
obs zs 1 1 Z 4
