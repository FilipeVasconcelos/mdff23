# Example 26 : fcc copper, Morse potential (Girifalco and Weizer 1959)
# positions and cell relaxed (L-BFGS) from a distorted crystal
# same as mdff examples/ex26/config/control_opt.F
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
opt_printflag 1000

lmorse true
epsmor 0.3429
sigmamor 2.866
rhomor 1.3588
massit 63.546
