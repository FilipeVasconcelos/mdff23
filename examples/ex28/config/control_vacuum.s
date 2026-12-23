# Example 28 : NaCl (rigid ions, Born-Mayer + Ewald), Na sublattice shifted by 0.05 A
# NVE from rest : oscillation of the two sublattices (uniform TO mode)
# boundary : vacuum (sphere of cells in vacuum) : surface term on
# same as mdff examples/ex28/config/control_vacuum.F
lmd true
fposff rvn
cutshortrange 7.5
cutlongrange 7.5
lverletList true
skindiff 0.5
integrator nve-vv
npas 1000
dt 0.001
temp 0.0
nequil 0
nprint 1000
fprint 1

lcoulombic true
lautoES true
epsw 1e-6
lsurf true
massit 22.98977
massit 35.453
qit 1.0
qit -1.0
# Born-Mayer repulsion A exp(-B r) of Tosi and Fumi (rho = 0.317 A), no dispersion
# pairs Na-Na Na-Cl Cl-Cl
lbmhftd true
Abmhftd 424.097 1256.31 3488.98
Bbmhftd 3.154574 3.154574 3.154574
Cbmhftd 0.0 0.0 0.0
Dbmhftd 0.0 0.0 0.0
BDbmhftd 0.0 0.0 0.0
