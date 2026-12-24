# Example 33 : induced dipoles of the PIM of ex12 / ex22 on the same configuration
# (without the Wannier centres) ; DIPFF
# same as mdff examples/ex33/config/control_pim.F
lstatic true
fposff rnn
lverletList false
cutshortrange 5.0
cutlongrange 5.0
lcoulombic true
lautoES true
epsw 1e-8
massit 15.99994
massit 28.084
qit -2.0
qit 4.0
lbmhftd true
Abmhftd 7902.1862 1311.5888
Bbmhftd 4.54668 3.18568
Cbmhftd 13.145548 0.0
Dbmhftd 71.279951 0.0
BDbmhftd 2.64562 0.0
algo_pim scf_kO_precond
omegakO 0.7
conv_tol_ind 1e-8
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
