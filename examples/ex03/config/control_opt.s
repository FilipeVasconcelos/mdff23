lopt true
lverletList false
cutshortrange 100
skindiff 0.5
fposff rnn
ftrajff rvf
type_traj XDATCAR

opt_optimizer lbfgs
opt_eps_tol 1e-5
opt_nconf 1
opt_period 1
opt_printflag 1
opt_traj true


lnmlj          true    // switch on lj potential
epslj          1.0     // lennard-jones potential in [eV] = 119.8 K
sigmalj        1.0     // lennard-jones potential in [A]
massit         1.0     // in atomic mass unit
