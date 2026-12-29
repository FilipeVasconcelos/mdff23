# ex20 : NaCl rock salt (8 ions), Ewald sum only : Madelung energy (same as mdff ex20)
# ------------
#   Global 
# ------------
lstatic true 
fposff rnn
ftrajff rvf
lverletList true 
cutshortrange  2.5 
cutlongrange   2.5
skindiff  1.0 
lreduced false 
lpstress true
# ------------
#   Field
# ------------
lcoulombic true 
lautoES true 
epsw     __EPSW__
massit 22.989769 # Na
massit 35.453    # Cl
qit     1.0     # Na     
qit    -1.0     # Cl
