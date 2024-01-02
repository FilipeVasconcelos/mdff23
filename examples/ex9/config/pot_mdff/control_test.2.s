# ------------
#   Global 
# ------------
fposff rvf
lverletL true 
cutshortrange  7.2 
cutlongrange   7.2
skindiff  1.0 
lstatic true 
lreduced false 
lpstress true
# ------------
#   Field
# ------------
lcoulombic false 
lautoES true 
epsw     1e-12 
lbhmft  false
lbhmftd true
massit 15.99994 # O
massit 28.084   # Si
massit 10.811   # B
!INCLUDE <IONS.POT>
#--------------
#  BHMFTD
#--------------
lbhmftd true 
#         O-O             O-Si                O-B 
#         (eV)            (eV)                (eV)
Abhmftd 1.26277351E+04    1.31294927E+03      6.51712643E+02
Bbhmftd 5.0222184671669   3.1860795159        3.251153569410612
Cbhmftd   15.177181       1.1950537           0.0
Dbhmftd   82.256749       4.1831138           0.0
BDbhmftd  1.889           4.15739913          0.0
!INCLUDE <BHMFT.POT>  
# ------------
#    PIM 
# ------------
algo_pim scfkO
omegakO 0.7
conv_tol_ind  1e-6 
algo_extrapolate_dipole aspc
extrapolate_order 2   
min_scf_pim_iter 10  
max_scf_pim_iter 100
!INCLUDE <PIM.POT>
!INCLUDE <PIMD.POT>
