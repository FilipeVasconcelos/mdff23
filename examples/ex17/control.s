# Example 17: BMLJ (Kob-Andersen A80B20, reduced units), same parameters as mdff examples/ex17
# ======================================
# main parameters
# ======================================
lmd            true
fposff         __FPOSFF__ 
ftrajff        rvf
cutshortrange  2.5   // lj short range cut off
lverletList    false 
skindiff       0.25
lreducedN      true
#lstatic        true
# ======================================
# parameters for the molecular dynamics 
# ======================================
integrator     nve-vv  // NVE ensemble velocity verlet
npas           __NPAS__    // number of md steps
#npas           1    // number of md steps
dt             0.003   // time step    [ps]
temp           1.0   // temperature  [K]
nprint         10000   // printing info each nprint
fprint         1000  // printing info to OSZIFF
cprint         10000   // printing config to CONTFF
tprint         __TPERIOD__ 
tstart         __TSTART__
nequil         __NEQUIL__    // equilibration for nequil steps
nequilT        1       // period of rescaling 
tauTberendsen  0.003
# ======================================
# parameters for the force-field 
# ======================================
lnmlj          true               // switch on lj potential
trunc          no 
epslj          1.0 1.5 0.5        // lennard-jones potential in [eV] = 119.8 K
sigmalj        1.0 0.8 0.88       // lennard-jones potential in [A]
massit         1.0                // in atomic mass unit
massit         1.0                // in atomic mass unit
