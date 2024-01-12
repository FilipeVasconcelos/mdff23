# Example X: BMLJ 
# ======================================
# main parameters
# ======================================
#fposff         rnn
fposff         rvf
lnmlj          true    // switch on lj potential
cutshortrange  2.5   // lj short range cut off
lverletL       true 
#lverletL       false 
trunc          linear 
skindiff 0.5
# ======================================
# parameters for the molecular dynamics 
# ======================================
integrator     nve-vv  // NVE ensemble velocity verlet
npas           100000    // number of md steps
dt             0.00001   // time step    [ps]
temp           5.0   // temperature  [K]
nprint         100   // printing info each nprint
fprint         100   // printing info to OSZIFF
cprint         100   // printing config to CONTFF
nequil         100000    // equilibration for nequil steps
nequilT        1       // period of rescaling 
tauTberendsen .0000001
# ======================================
# parameters for the force-field 
# ======================================
epslj          1.0 1.5 0.5           // lennard-jones potential in [eV] = 119.8 K
sigmalj        1.0 0.8 0.88                // lennard-jones potential in [A]
massit         1.0                // in atomic mass unit
massit         1.0                // in atomic mass unit
