# Example 0: Minimum settings
# ============================
# main parameters
# ============================
lstatic true
cutshortrange 10.0 
lverletList true 
skindiff  1.0
# ============================
# md parameters 
# ============================
integrator nve-vv
temp 10.0
npas 0
dt .001
tauTberendsen .001
nprint 1
fprint 0
nequil 0
# ============================
# parameters for the force-field 
# ============================
lnmlj   true
trunc no 
epslj   .010323576
sigmalj 3.405
massit 39.95
