# Example X: BMLJ 
# ======================================
# main parameters
# ======================================
fposff         rnn
#fposff         rvf
lnmlj          true    // switch on lj potential
cutshortrange  2.5   // lj short range cut off
lverletL       false 
trunc          no 
skindiff 0.25
#lstatic        true
# ======================================
# parameters for the molecular dynamics 
# ======================================
integrator     nve-vv  // NVE ensemble velocity verlet
npas           100000    // number of md steps
#npas           1    // number of md steps
dt             0.003   // time step    [ps]
temp           1.0   // temperature  [K]
nprint         10000   // printing info each nprint
fprint         1000   // printing info to OSZIFF
cprint         1000   // printing config to CONTFF
nequil         100000    // equilibration for nequil steps
nequilT        1       // period of rescaling 
tauTberendsen 0.003
# ======================================
# parameters for the force-field 
# ======================================
epslj          1.0 1.5 0.5           // lennard-jones potential in [eV] = 119.8 K
sigmalj        1.0 0.8 0.88                // lennard-jones potential in [A]
massit         1.0                // in atomic mass unit
massit         1.0                // in atomic mass unit
