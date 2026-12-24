# Example 11 : run 2, polarizable ions (PIM), 2500 K NVE 1 ps with rescaling
# same parameters as mdff/examples/ex11 (control_template.F + quench.config, run 2)
lmd true
fposff rnn
lverletList true
cutshortrange 5.0
cutlongrange 5.0
skindiff 1.0
#------------------------
#    MD : 2500 K, NVE 1 ps with velocity rescaling during 0.9 ps
#------------------------
integrator nve-vv
npas 2000
dt 0.0005
nprint 20
fprint 20
tprint 2000
temp 2500.0
nequil 1800
nequil_period 10
#------------------------
#    Field
#------------------------
lcoulombic true
lautoES true
epsw 1e-4
massit 15.99994  # O
massit 28.084    # Si
qit -2.0         # O
qit 4.0          # Si
lbmhftd true
#         O-O         O-Si        Si-Si
Abmhftd   7902.1862   1311.5888   0.0
Bbmhftd   4.54668     3.1860795159     0.0
Cbmhftd   13.145548   0.0         0.0
Dbmhftd   71.279951   0.0         0.0
BDbmhftd  2.64562     0.0         0.0
#------------------------
#    PIM
#------------------------
algo_pim scf_kO_subspace   # same name in mdff (old scf_kO_v4_1)
omegakO 0.7
conv_tol_ind 1e-6
algo_extrapolate_dipole aspc
extrapolate_order 4
polit 1.59150 0.0 0.0 0.0 1.59150 0.0 0.0 0.0 1.59150   # O
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0               # Si
lpoldamping 0 0 0 true    # O-O
pol_damp_b 0 0 0 4.74888
pol_damp_c 0 0 0 2.227
pol_damp_k 0 0 0 4
lpoldamping 0 0 1 true    # O-Si
pol_damp_b 0 0 1 3.66480
pol_damp_c 0 0 1 1.44589
pol_damp_k 0 0 1 4
