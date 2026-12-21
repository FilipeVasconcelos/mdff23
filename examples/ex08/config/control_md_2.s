# Example 8 : NPT (isotropic, Nose Hoover chains) lennard jones argon, run 2
# same parameters as mdff/examples/ex08 (control_md_2.F)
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
integrator     npt-nhcnp
npas           40000
dt             0.001
nprint         2000 
fprint         10
tprint         10 
temp           85.0
press          0.05     # GPa
nhc_n          2
nhc_yosh_order 1
nhc_mults      1
timesca_thermo 1.0 
timesca_baro   1.0 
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
