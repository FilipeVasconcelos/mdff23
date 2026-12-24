# Example 32 : TiO2 anatase (216 ions), PIM of Corradini et al. (2015) as in ex13
# 50 NVE steps from 1500 K, induced dipoles with algo_pim scf_kO_precond_linmin
# same as mdff examples/ex32/config/control_scf_kO_precond_linmin.F
lmd true
fposff rvf
lverletList false
cutshortrange  5.0
cutlongrange   5.0
skindiff  1.0
integrator nve-vv
npas       50
dt         0.001
temp       1500.0
nprint     1
fprint     1
lcoulombic true
lautoES true
epsw     1e-8
lbmhftd true
massit 47.867   # Ti
massit 15.99994 # O
qit     4.0     # Ti
qit    -2.0     # O
#         Ti-Ti      Ti-O            O-O  (eV, A)
Abmhftd  0.0        1170.0896       7902.1866
Bbmhftd  0.0           2.86431         4.54668
Cbmhftd  0.0           0.0            13.145549
Dbmhftd  0.0           0.0            71.279954
BDbmhftd 0.0           0.0             2.64562
# PIM
algo_pim scf_kO_precond_linmin
algo_extrapolate_dipole aspc
extrapolate_order 4
omegakO 0.7
conv_tol_ind  1e-7
min_scf_pim_iter 1
max_scf_pim_iter 100
# Ti type
polit 0.20442 0.0 0.0  0.0 0.20442  0.0  0.0 0.0 0.20442
# O  type 
polit 1.5915 0.0 0.0 0.0 1.5915 0.0 0.0 0.0 1.5915
# ----------------------------
#  Damping 
# ----------------------------
# Oxygen  O-O
lpoldamping 1 1 1 true 
pol_damp_b 1 1 1 4.74888 
pol_damp_c 1 1 1 2.227
pol_damp_k 1 1 1 4
# O polarized by Ti
lpoldamping 1 1 0 true
pol_damp_b 1 1 0 3.90122
pol_damp_c 1 1 0 2.13327
pol_damp_k 1 1 0 4
# Ti polarized by O
lpoldamping 0 0 1 true
pol_damp_b 0 0 1 3.90122
pol_damp_c 0 0 1 -1.90330
pol_damp_k 0 0 1 4
# Ti-Ti (was "1 1 1 false", which switched off the O-O damping)
lpoldamping 0 0 0 false
