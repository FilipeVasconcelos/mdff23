# Example 31 : hessian of the 20 inherent structures and vibrational free energy
# reads ISCFF (positions and forces : fposff rvf) and ISTHFF
# same as mdff examples/ex31/config/control_fvib.F
lvib true
cutshortrange 8.5
fposff rvf
vibcalc vib+fvib
nconf 20
resdos 0.1
omegamax 2.0
lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
