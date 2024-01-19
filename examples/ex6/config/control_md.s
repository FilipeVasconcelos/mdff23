# ------------
#   Global 
# ------------
fposff rnn
lverletL false 
cutshortrange  8.5 
skindiff  1.0 
lstatic false
lreduced false 
lpstress true
#------------------------
#    MD
#------------------------
integrator     nvt-nhcn
npas           40000
dt             0.006
nprint         100 
fprint         100
tprint         5 
nhc_n          3 
nhc_yosh_order 3 
nhc_mults      2
timesca_thermo 2.0 
temp           119.8
# ------------
#   Field
# ------------
massit 39.95    # Ar
#--------------
#  BHMFTD
#--------------
trunc linear
lnmlj true 
epslj   .010323576
sigmalj 3.405


