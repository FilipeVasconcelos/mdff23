!#Example 21: LJ argon, NVE reference run

! ======================================================================
! main parameters
! ======================================================================
lmd true
cutshortrange  8.5     ! lj short range cut off
fposff rnn
! ======================================================================
! parameters for the molecular dynamics
! ======================================================================
integrator     nve-vv  ! NVE ensemble velocity verlet
npas           20000   ! number of md steps
dt             0.001   ! time step    [ps]
temp           90.0    ! initial temperature  [K]
nprint         1000    ! printing info each nprint
fprint         1       ! printing info to OSZIFF
nequil         0       ! no equilibration
! ======================================================================
! parameters for the force-field
! ======================================================================
lnmlj true
trunc linear           ! smooth truncation : needed to see Htot conservation
epslj 0.010323576
sigmalj 3.405
massit 39.95
