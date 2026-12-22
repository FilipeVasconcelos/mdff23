# ------------
#   Global 
# ------------
lmd true
cutshortrange  __CUTOFF_SR__
cutlongrange   __CUTOFF_LR__
skindiff       0.1
lverletList    true
lwrite_restart __RESTART__
fposff         __DATA__
ftrajff        rvf
# mdff23 always writes TRAJFF : ltraj = __LTRAJ__ in quench.config,
# when false the period is npas (last configuration only)
tstart         0
tprint         __ITRAJ_PERIOD__
#------------------------
#    MD
#------------------------
integrator     __INTEGRATOR__
npas           __NPAS__
dt             __DT__
nprint         __NPRINT__
fprint         __FPRINT__
!INCLUDE <thermostat>
!INCLUDE <barostat>
!INCLUDE <rescaling>
# ------------
#   Field
# ------------
lcoulombic true
lautoES    true
epsw       1.e-6
lbmhftd    true
!INCLUDE <IONS.POT>
!INCLUDE <BMHFTD.POT>
# ------------
#    PIM 
# ------------
# scf induced dipole convergence criteria
min_scf_pim_iter 6
max_scf_pim_iter 6
conv_tol_ind     1e-4
!INCLUDE <PIM.POT>
