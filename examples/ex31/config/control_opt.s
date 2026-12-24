# Example 31 : inherent structures of the 20 configurations of TRAJFF (L-BFGS)
# writes ISCFF and ISTHFF
# same as mdff examples/ex31/config/control_opt.F
lopt true
lverletList false
cutshortrange 8.5
fposff rnn
ftrajff rnn
coordff Cartesian
opt_optimizer lbfgs
opt_var pos
opt_eps_tol 1e-8
opt_nconf 20
opt_period 1
opt_printflag 1
lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
