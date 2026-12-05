# two charges and two polarizabilities (reduced units, mdff23_RED.x)
lstatic true
fposff rvf
ftrajff rvf
cutlongrange 5.0
lcoulombic true
lautoES false
kES 11 11 11
alphaES 0.8
doefg true
lsurf false
qit 1.0
qit -1.0
qit 0.0
qit 0.0
algo_pim scf
min_scf_pim_iter 3
max_scf_pim_iter 200
conv_tol_ind 1e-12
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
polit 0.1 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
polit 0.1 0.0 0.0 0.0 0.1 0.0 0.0 0.0 0.1
