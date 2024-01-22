# ------------
#   Global 
# ------------
#lmd true 
lstatic true
fposff rnn
ftrajff rnn
lverletList false 
cutshortrange  8.5 
cutlongrange   8.5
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
epsw     1e-12 
lbhmft  false
lbhmftd true
massit 47.867   # Ti
massit 15.99994 # O
qit     4.0     # Ti 
qit    -2.0     # O     
#--------------
#  BHMFTD
#--------------
lbhmftd true 
#        Ti-Ti         Ti-O           O-O
Abhmftd  0.0          1170.0896       7902.1866
Bbhmftd  0.0           2.86431         4.54668
Cbhmftd  0.0           0.0             13.145549
Dbhmftd  0.0           0.0             71.279954
BDbhmftd 0.0           0.0             2.64562
!INCLUDE <BHMFT.POT>  
# ------------
#    PIM 
# ------------
algo_pim scfkO
omegakO 0.7
conv_tol_ind  1e-12 
algo_extrapolate_dipole aspc
extrapolate_order 0   
min_scf_pim_iter 3
max_scf_pim_iter 100
!INCLUDE <PIM.POT>
# ----------------------------
# Polarizabilities
# ----------------------------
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

# Oxygen  O-Ti
lpoldamping 1 1 0 true
pol_damp_b 1 1 0 3.90122
pol_damp_c 1 1 0 2.13327
pol_damp_k 1 1 0 4

# Oxygen  Ti-O
lpoldamping 0 0 1 true
pol_damp_b 0 0 1 3.90122
pol_damp_c 0 0 1 -1.90330
pol_damp_k 0 0 1 4

# Oxygen  Ti-Ti
lpoldamping 1 1 1 false






