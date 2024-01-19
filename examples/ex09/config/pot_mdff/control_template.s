# ------------
#   Global 
# ------------
lstatic true 
fposff rnn
ftrajff rvf
lverletList true 
cutshortrange  __RCUT__ 
cutlongrange   __RCUT__
skindiff  1.0 
lreduced false 
lpstress true
# ------------
#   Field
# ------------
lcoulombic __COUL__ 
lautoES true 
epsw     __EPSW__ 
lbhmft  __BHMFT__
lbhmftd __BHMFTD__
massit 15.99994 # O
massit 28.084   # Si
massit 10.811   # B
!INCLUDE <IONS.POT>
!INCLUDE <BHMFTD.POT>  
!INCLUDE <BHMFT.POT>  
# ------------
#    PIM 
# ------------
algo_pim scfkO
omegakO 0.7
conv_tol_ind  __CONV_SCF__ 
algo_extrapolate_dipole aspc
extrapolate_order 2   
min_scf_pim_iter 10  
max_scf_pim_iter 100
!INCLUDE <PIM.POT>
!INCLUDE <PIMD.POT>
