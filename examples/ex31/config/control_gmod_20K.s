# Example 31 : fcc argon (32 atoms), configurations displaced along each normal mode
# quantum harmonic oscillator at tempmod = 20 K
# same as mdff examples/ex31/config/control_gmod_20K.F
lvib true
cutshortrange 5.2
fposff rnn
seed 7
vibcalc vib+gmod
nconf 1
resdos 0.1
omegamax 2.0
ngconf 50
tempmod 20.0
lnmlj true
trunc linear
massit 39.948
epslj 0.010323
sigmalj 3.405
