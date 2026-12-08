# Example 7 : NVT (Nose Hoover Chain) lennard jones argon, architecture (211)
# same parameters as mdff/examples/ex07 (control_md_1.F)
lmd true
fposff rnn
lverletList false
cutshortrange 8.5
skindiff 1.0
integrator nvt-nhcn
npas 40000
dt 0.006
nprint 100
fprint 100
tstart 0
tprint 5
temp 119.8
nhc_n 2
nhc_yosh_order 1
nhc_mults 1
timesca_thermo 2.0
massit 39.95
lnmlj true
trunc no
epslj 0.010323576
sigmalj 3.405
