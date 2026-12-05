# Example 14 : LJ NVE, first half, writes RESTART
# same parameters as mdff/examples/ex14 (control_md_splited_run1_lj.F)
lmd true
npas 4000
fprint 10
nequil 2000
nequil_period 10
lwrite_restart true
full_restart false
lverletList true
cutshortrange 8.5
skindiff 1.0
fposff rnn
tprint 10
integrator nve-vv
dt 0.001
temp 86.56
nprint 100
massit 39.95
lnmlj true
trunc no
epslj 0.010323576
sigmalj 3.405
