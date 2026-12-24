# Example 31 : liquid argon (108 atoms, Lennard-Jones), 120 K
# step 1 : MD, 20 configurations in TRAJFF (every 1 ps)
# same as mdff examples/ex31/config/control_md.F
lmd true
fposff rnn
ftrajff rnn
cutshortrange 8.5
lverletList true
skindiff 0.3
seed 1234
integrator nve-vv
npas 6000
dt 0.005
temp 120.0
nequil 2000
nequil_period 10
nprint 1000
fprint 10
tstart 2200
tprint 200
lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
