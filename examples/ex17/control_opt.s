lopt true
opt_nconf __NCONF__
opt_eps_tol 1e-5
opt_period 1
opt_printflag 2 

fposff         rvf
ftrajff        rvf
cutshortrange  3.0  // lj short range cut off
lverletL       false 
skindiff       0.25
lreducedN      true
# ======================================
# parameters for the force-field 
# ======================================
lnmlj          true               // switch on lj potential
trunc          linear 
epslj          1.0 1.5 0.5        // lennard-jones potential in [eV] = 119.8 K
sigmalj        1.0 0.8 0.88       // lennard-jones potential in [A]
massit         1.0                // in atomic mass unit
massit         1.0                // in atomic mass unit
