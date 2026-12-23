# Example 11 : run 1, rigid ions (RI), 2500 K NVE 1 ps with rescaling
# same parameters as mdff/examples/ex11 (control_template.F + quench.config, run 1)
lmd true
fposff rnn
lverletList true
cutshortrange 5.0
cutlongrange 5.0
skindiff 1.0
#------------------------
#    MD : 2500 K, NVE 1 ps with velocity rescaling during 0.9 ps
#------------------------
integrator nve-vv
npas 2000
dt 0.0005
nprint 20
fprint 20
tprint 2000
temp 2500.0
nequil 1800
nequil_period 10
#------------------------
#    Field
#------------------------
lcoulombic true
lautoES true
epsw 1e-4
massit 15.99994  # O
massit 28.084    # Si
qit -2.0         # O
qit 4.0          # Si
lbmhftd true
#         O-O         O-Si        Si-Si
Abmhftd   7902.1862   1311.5888   0.0
Bbmhftd   4.54668     3.1860795159     0.0
Cbmhftd   13.145548   0.0         0.0
Dbmhftd   71.279951   0.0         0.0
BDbmhftd  2.64562     0.0         0.0
