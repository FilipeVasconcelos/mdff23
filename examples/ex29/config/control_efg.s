# Example 29 : electric field gradients of the 20 configurations of TRAJFF
# point charges +-1, Ewald ; distributions of vzz, eta and of the Czjzek components U_i
# same as mdff examples/ex29/config/control_efg.F
lefg true
fposff rnn
cutlongrange 8.0
lverletList true
skindiff 0.5
lcoulombic true
lautoES true
epsw 1e-6
massit 22.98977
massit 35.453
qit 1.0
qit -1.0
ncefg 20
lefg_stat true
vzzmin -4.0
umin -2.0
reseta 0.05
resvzz 0.1
resu 0.1
