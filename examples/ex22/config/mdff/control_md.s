# Example 22 : PIM MD 102 atoms SiO2 (ex12 model), configurations for the DFT fit
# same parameters and methods as mdff/examples/ex22 (control_md.F)
lmd true
fposff rnn
lverletList true
cutshortrange 5.0
cutlongrange 5.0
skindiff 1.0
tprint 1000
integrator nvt-nhcn
npas 4000
dt 0.0005
nprint 10
fprint 10
nhc_n 3
nhc_yosh_order 3
nhc_mults 2
timesca_thermo 1.0
temp @TEMP@
lcoulombic true
lautoES true
epsw 1e-5
massit 15.99994
massit 28.084
qit -2.0
qit 4.0
lbmhftd true
Abmhftd 7902.1862 1311.5888
Bbmhftd 4.54668 3.1860795159
Cbmhftd 13.145548 0.0
Dbmhftd 71.279951 0.0
BDbmhftd 2.64562 0.0
algo_pim scf_kO_precond
omegakO 0.7
conv_tol_ind 1e-6
algo_extrapolate_dipole aspc
extrapolate_order 4
polit 1.59150 0.0 0.0 0.0 1.59150 0.0 0.0 0.0 1.59150
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
lpoldamping 0 0 0 true
pol_damp_b 0 0 0 4.74888
pol_damp_c 0 0 0 2.227
pol_damp_k 0 0 0 4
lpoldamping 0 0 1 true
pol_damp_b 0 0 1 3.66480
pol_damp_c 0 0 1 1.44589
pol_damp_k 0 0 1 4
