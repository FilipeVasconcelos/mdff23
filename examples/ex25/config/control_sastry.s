# Example 25 : relaxation of a distorted fcc argon crystal (256 atoms)
# positions at fixed cell, conjugate gradient of S. Sastry
# same as mdff examples/ex25/config/control_sastry.F
lopt true
lverletList false
cutshortrange 8.5
fposff rnn
ftrajff rnn
coordff Cartesian

opt_optimizer sastry
opt_var pos
opt_eps_tol 1e-6
opt_nconf 1
opt_period 1
opt_printflag 1

lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
