# ------------
#   Global 
# ------------
lmd true
fposff rnn
lverletList false 
cutshortrange  8.5 
skindiff  1.0 
#------------------------
#    MD
#------------------------
integrator     nvt-nhcn
npas           40000
dt             0.006
nprint         10000 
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
lnmlj true 
trunc linear
epslj   .010323576
sigmalj 3.405


