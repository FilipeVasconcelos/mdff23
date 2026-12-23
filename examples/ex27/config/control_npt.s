lmd true
seed @SEED@
fposff rvf
ftrajff rvf
lverletList true
cutshortrange  6.5
cutlongrange   8.0
skindiff       0.3
integrator     npt-nhcnp
npas           @NPAS@
dt             0.0016
nprint         10
fprint         10
cprint         @NPAS@
tstart         0
tprint         @TPRINT@
temp           @TEMP@
press          0.0     # GPa
nhc_n          3
nhc_yosh_order 3
nhc_mults      2
timesca_thermo 0.5
timesca_baro   1.0
lautoES        true
lcoulombic     true
epsw           1e-5
massit 15.99994   # O
massit 28.084     # Si
qit   -0.955209   # O
qit    1.910418   # Si
# CHIK (Carre, Horbach, Ispas, Kob, EPL 82, 17001 (2008))
# V = A exp(-B r) - C / r^6 + D24 / r^24, shifted and smoothed at rc = 6.5 A
# V_s = ( V(r) - V(rc) ) exp ( - gamma2 / ( r - rc )^2 ), gamma2 = 0.05 A^2
# (Carre, Ispas, Horbach, Kob, Comput. Mater. Sci. 124, 323 (2016))
lbmhft        true
lsmooth_bmhft true
gamma2_bmhft  0.05
#          O-O          O-Si          Si-Si
Abmhftd    659.595398   27029.419922  3150.462646
Bbmhftd    2.590066     5.158606      2.851451
Cbmhftd    26.836679    148.099091    626.751953
Dbmhftd    0.0          0.0           0.0
D24bmhft   113.0        29.0          3423200.0
