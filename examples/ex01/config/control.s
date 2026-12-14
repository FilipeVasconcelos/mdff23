!#Example 1: LJ fcc structure at low temperature

! ======================================================================
! main parameters
! ======================================================================
lmd true
cutshortrange  8.5     ! lj short range cut off
fposff rnn
//lreducedN true
! ======================================================================
! parameters for the molecular dynamics 
! ======================================================================
integrator     nve-vv  ! NVE ensemble velocity verlet
npas           5000      ! number of md steps
dt             0.001     ! time step    [ps]
temp           90.0    ! temperature  [K]
nprint         100       ! printing info each nprint
fprint         1         ! printing info to OSZIFF
nequil         1000      ! equilibration for nequil steps
nequil_period  1         ! period of rescaling 
seed           1         ! random generator initialisation (reproducible velocities)
#lcsvr          true      ! stochastic velocity rescaling (csvr) during nequil steps
#taucsvr        0.1       ! csvr relaxation time [ps]
! ======================================================================
! parameters for the force-field 
! ======================================================================
lnmlj true
trunc no 
epslj 0.010323576
sigmalj 3.405
massit 39.95
