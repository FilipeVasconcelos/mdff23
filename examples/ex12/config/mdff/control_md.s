# ------------
#   Global 
# ------------
fposff rnn
lverletL false 
cutshortrange  5.0 
cutlongrange   5.0
skindiff  1.0 
lstatic false
lreduced false 
lpstress true
#------------------------
#    MD
#------------------------
integrator     nvt-nhcn
npas           4000
dt             0.0005
nprint         10 
fprint         10
tprint         2
nhc_n          3 
nhc_yosh_order 3 
nhc_mults      2
timesca_thermo 1.0 
temp           2500.0
# ------------
#   Field
# ------------
lcoulombic true 
lautoES false 
#epsw     1e-8
alphaES 0.59185
kES 6 6 6
massit 15.99994 # O
massit 28.084   # Si
massit 10.811   # B
qit    -2.0     # O     
qit     4.0     # Si 
qit     3.0     # B 
#--------------
#  BHMFTD
#--------------
lbhmftd true 
#         O-O             O-Si                
#         (eV)            (eV)               
Abhmftd  7902.186     1311.5888    
Bbhmftd   4.54668      3.1860795159       
Cbhmftd  13.145549       0.0 
Dbhmftd  71.279954       0.0        
BDbhmftd  2.64562         0.0      
# ------------
#    PIM 
# ------------
#algo_pim scfkO
#omegakO 0.7
algo_pim scf
conv_tol_ind 1e-8
algo_extrapolate_dipole aspc
extrapolate_order 4   
min_scf_pim_iter 3 
max_scf_pim_iter 20
# ----------------------------
# Polarizabilities
# ----------------------------
# O  type 
polit 1.59150 0.0 0.0   0.0 1.59150 0.0   0.0 0.0 1.59150
# Si type
polit 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 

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

