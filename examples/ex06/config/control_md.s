# Example 6 : NVT (Nose Hoover) lennard jones argon 
# same parameters as mdff/examples/ex06 (control_md.F)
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
integrator     nvt-nh
npas           40000
dt             0.006
nprint         100 
fprint         100
tprint         5 
timesca_thermo 2.0 
temp           119.8
# ------------
#   Field
# ------------
massit 39.95    # Ar
#--------------
#  LJ
#--------------
lnmlj true 
trunc no
epslj   .010323576
sigmalj 3.405
