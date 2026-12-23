# Example 26 : fcc copper, Morse potential (Girifalco and Weizer 1959)
# 2 ps of velocity rescaling at 300 K, then 4 ps of NVE (relaxed crystal)
# same as mdff examples/ex26/config/control_md.F
lmd true
cutshortrange 8.5
lverletList true
skindiff 0.5
fposff rnn
integrator nve-vv
npas 3000
dt 0.002
temp 300
nprint 1000
fprint 10
seed 12345
nequil 1000
nequilT 10

lmorse true
epsmor 0.3429
sigmamor 2.866
rhomor 1.3588
massit 63.546
