# ------------
#   Global 
# ------------
#lmd true 
lstatic true
fposff rnn
ftrajff rnn
lverletList false 
cutshortrange  5.0 
cutlongrange   5.0
skindiff  1.0 
lpstress true
#------------------------
#    MD
#------------------------
integrator     nvt-nhcn
npas           40000
dt             0.0005
nprint         50 
fprint         10
cprint         1000
nhc_n          3 
nhc_yosh_order 3 
nhc_mults      2
timesca_thermo 0.1 
temp           2500.0
tstart         20000
tprint         10
type_traj      XDATCAR
# ------------
#   Field
# ------------
lcoulombic true 
lautoES true 
epsw     1e-5 
lbmhft  false
lbmhftd true
massit 15.99994 # O
massit 28.084   # Si
massit 47.867   # Ti
qit    -2.0     # O     
qit     4.0     # Si 
qit     4.0     # Ti 
#--------------
#  BMHFTD
#--------------
lbmhftd true 
#         O-O             O-Si                O-Ti 
#         (eV)            (eV)                (eV)
Abmhftd 7902.1866      1311.5888           1170.0896             
Bbmhftd    4.54668        3.1860795159             2.86431  
Cbmhftd  13.145549       0.0                  0.0 
Dbmhftd   71.279954      0.0                  0.0
BDbmhftd  2.64562        0.0                  0.0
!INCLUDE <BMHFT.POT>  
# ------------
#    PIM 
# ------------
algo_pim scf_kO_precond
omegakO 0.7
conv_tol_ind  1e-5 
algo_extrapolate_dipole aspc
extrapolate_order 0   
min_scf_pim_iter 3
max_scf_pim_iter 100
!INCLUDE <PIM.POT>
# ----------------------------
# Polarizabilities
# ----------------------------
# O  type 
polit 1.5915 0.0 0.0 0.0 1.5915 0.0 0.0 0.0 1.5915
# Si type
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 
# Ti type
polit 0.20442 0.0 0.0  0.0 0.20442  0.0  0.0 0.0 0.20442

# ----------------------------
#  Damping 
# ----------------------------
# Oxygen  O-O
lpoldamping 0 0 0 true 
pol_damp_b 0 0 0 4.74888 
pol_damp_c 0 0 0 2.227
pol_damp_k 0 0 0 4

# Oxygen  O-Si
lpoldamping 0 0 1 true
pol_damp_b 0 0 1 3.66480
pol_damp_c 0 0 1 1.44589
pol_damp_k 0 0 1 4

# Oxygen  O-Ti
lpoldamping 0 0 2 true
pol_damp_b 0 0 2 3.90122
pol_damp_c 0 0 2 2.13327
pol_damp_k 0 0 2 4


# Oxygen  Ti-O
lpoldamping 2 2 0 true
pol_damp_b 2 2 0 3.90122
pol_damp_c 2 2 0 -1.90330
pol_damp_k 2 2 0 4

# Oxygen  Ti-Si
lpoldamping 2 2  1 false

# Oxygen  Ti-Ti
lpoldamping 2 2 2 false






