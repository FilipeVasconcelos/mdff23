# Example 3 : local optimisation (lbfgs) of LJ clusters
# same parameters as mdff/examples/ex03 (control_opt.F)
lopt true
lverletList false
cutshortrange 50.0
skindiff 1.0
fposff rnn
ftrajff rvf
opt_optimizer lbfgs
opt_eps_tol 1e-8
opt_nconf 1
opt_period 1
opt_printflag 1
opt_traj true
lnmlj   true
trunc no
epslj   1.0
sigmalj 3.405
massit  1.0
