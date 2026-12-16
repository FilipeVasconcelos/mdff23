!#Example 23: LJ argon, Nose-Hoover chain of 2 thermostats (same as mdff/examples/ex23)
lmd true
cutshortrange  8.5
fposff rnn
integrator     nvt-nhc2
npas           5000   ! number of md steps
dt             0.002   ! time step [ps]
temp           90   ! target temperature [K]
nprint         1000
fprint         10   ! OSZIFF every 10 steps (for the plot)
seed           12345   ! reproducible random numbers
timesca_thermo 0.1   ! thermostat time scale [ps]
lnmlj true
trunc linear
epslj 0.010323576
sigmalj 3.405
massit 39.95
