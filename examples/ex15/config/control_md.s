# ------------------
#   Global 
# ------------------
lmd true
fposff rnn
ftrajff rvf
lverletList true 
cutshortrange  5.0 
cutlongrange   5.0
skindiff       1.0 
#------------------------
#    MD
#------------------------
integrator     nve-vv 
npas           10000
dt             0.0016
nprint         1000
fprint         10
cprint         1000
tstart         0
tprint         10
nequil         10000
nequil_period   1
temp           2500.0
lcsvr true 
taucsvr        0.1     # ps (CP2K CSVR TIMECON 100 fs, DL_POLY Nose-Hoover 0.1 ps)
# -------------------
#   Field
# -------------------
lautoES true 
lcoulombic true
epsw   1e-5
massit 15.99994 # O
massit 28.084   # Si
qit    -1.2     # O     
qit     2.4     # Si 
#------------------
#      BMHFT
#------------------
#          O-O             O-Si      Si-Si          
#         (eV)            (eV)       (eV)        
lbmhft  true
Abmhftd  1388.773 18003.7572         0.0
Bbmhftd     2.760     4.87318        0.0
Cbmhftd   175.00    133.5381         0.0
Dbmhftd     0.0       0.0            0.0
