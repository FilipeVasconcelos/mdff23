# Example 14 : PIM SiO2 NVT, second half, starts from RESTART
# same parameters as mdff/examples/ex14 (control_md_splited_run2_pim_nvt.F)
lmd true
integrator nvt-nhcn
nhc_n 2
nhc_yosh_order 1
nhc_mults 1
timesca_thermo 2.0
npas 500
lwrite_restart false
full_restart true
lverletList true
cutshortrange 5.0
cutlongrange 5.0
skindiff 1.0
fposff rnn
tprint 2000
dt 0.0005
temp 2500.0
nprint 10
fprint 1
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
# mdff uses scf_kO_precond_linmin (not in mdff23) : scf_kO_precond here
algo_pim scf_kO_precond_linmin
omegakO 0.7
conv_tol_ind 1e-5
algo_extrapolate_dipole aspc
extrapolate_order 4
min_scf_pim_iter 3
max_scf_pim_iter 100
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
