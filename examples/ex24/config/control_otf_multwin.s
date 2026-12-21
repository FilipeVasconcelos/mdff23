!#Example 24: liquid argon (Rahman 1964), MSD and VACF on the fly, msdalgo otf_multwin (same as mdff/examples/ex24)
lmd true
cutshortrange  8.5
fposff rnn
seed           12345
integrator     nve-vv
npas           25000   ! 50 ps
dt             0.002   ! [ps]
temp           94.4    ! [K] Rahman 1964
nprint         5000
fprint         10
cprint         25000
tprint         100000
nequil         5000    ! 10 ps of velocity rescaling
nequilT        10
lmsd           true    ! mean square displacement -> MSDFF
lvacf          true    ! velocity auto-correlation -> VACFFF
npropr         1       ! msd/vacf sampled every step
npropr_start   5000    ! after the equilibration
msdalgo        otf_multwin
nblcel         10
nblocks        5
tcormax        40.0    ! [ps]
it0            10      ! a time origin every 10 samples
tdifmax        2.0     ! [ps]
lnmlj true
trunc linear
epslj 0.010323576
sigmalj 3.405
massit 39.95
