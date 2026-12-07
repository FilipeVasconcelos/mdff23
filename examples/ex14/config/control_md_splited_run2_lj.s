# Example 14 : LJ NVE, second half, starts from RESTART
# same parameters as mdff/examples/ex14 (control_md_splited_run2_lj.F)
lmd true
npas 4000
fprint 1
nequil 0
lwrite_restart false
full_restart true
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
