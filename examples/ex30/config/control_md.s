# Example 30 : molten NaCl (216 rigid ions, Born-Mayer + Ewald), 1500 K
# step 1 : MD, 20 configurations written in TRAJFF (every 0.2 ps)
# same as mdff examples/ex30/config/control_md.F
lmd true
fposff rnn
ftrajff rnn
cutshortrange 8.0
cutlongrange 8.0
lverletList true
skindiff 0.5
seed 2912
integrator nve-vv
npas 4000
dt 0.002
temp 1500.0
nequil 2000
nequil_period 10
nprint 500
fprint 10
tstart 2100
tprint 100
lcoulombic true
lautoES true
epsw 1e-6
massit 22.98977
massit 35.453
qit 1.0
qit -1.0
# Born-Mayer repulsion A exp(-B r) of Tosi and Fumi, no dispersion
# pairs Na-Na Na-Cl Cl-Cl
lbmhftd true
Abmhftd 424.097 1256.31 3488.98
Bbmhftd 3.154574 3.154574 3.154574
Cbmhftd 0.0 0.0 0.0
Dbmhftd 0.0 0.0 0.0
BDbmhftd 0.0 0.0 0.0
