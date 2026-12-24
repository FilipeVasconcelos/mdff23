# Example 33 : dipoles of the oxygens from the Wannier centres of a CP2K (PBE)
# calculation on liquid SiO2 (102 ions, 2500 K, configuration of ex22)
# types : O (4 centres per ion), Si (none), X (the centres)
# same as mdff examples/ex33/config/control_wfc.F
lstatic true
fposff rnn
lverletList false
cutshortrange 5.0
cutlongrange 5.0
lcoulombic true
lautoES true
epsw 1e-8
massit 15.99994 # O
massit 28.084   # Si
massit 1.0      # X
qit -2.0
qit  4.0
qit  0.0
lwfc  4
lwfc  0
lwfc -1
rcut_wfc 0.71
lwrite_dip_wfc true
