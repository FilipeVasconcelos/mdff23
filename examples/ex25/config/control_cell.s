# Example 25 : relaxation of a distorted fcc argon crystal (256 atoms)
# positions and cell alternated (L-BFGS), until the energy does not change
# same as mdff examples/ex25/config/control_cell.F
lopt true
lverletList false
cutshortrange 8.5
fposff rnn
ftrajff rnn
coordff Cartesian

opt_optimizer lbfgs
opt_var all
opt_eps_tol 1e-6
opt_nconf 1
opt_period 1
opt_printflag 1

lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
