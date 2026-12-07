!#Example 15: LJ argon, NVT with the CSVR thermostat

! ======================================================================
! main parameters
! ======================================================================
lmd true
cutshortrange  8.5     ! lj short range cut off
fposff rnn
! ======================================================================
! parameters for the molecular dynamics
! ======================================================================
integrator     nve-vv  ! csvr acts on top of velocity verlet
npas           20000   ! number of md steps
dt             0.001   ! time step    [ps]
temp           90.0    ! target temperature  [K]
nprint         1000    ! printing info each nprint
fprint         1       ! printing info to OSZIFF
nequil         20000   ! thermostat active during the whole run (NVT)
nequilT        1       ! thermostat applied every step
lcsvr          true    ! stochastic velocity rescaling
taucsvr        0.1     ! csvr relaxation time [ps] (0 : instantaneous resampling)
! ======================================================================
! parameters for the force-field
! ======================================================================
lnmlj true
trunc linear           ! smooth truncation : needed to see Htot conservation
epslj 0.010323576
sigmalj 3.405
massit 39.95
