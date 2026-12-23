# Example 30 : first neighbours, fixed distance
# Na-Cl pairs closer than 4.0 A (first minimum of g_NaCl) ; Na-Na and Cl-Cl excluded (0.5 A)
# same as mdff examples/ex30/config/control_fixed.F
lvois1 true
fposff rnn
vois1algo fixed
nconf 20
nbmax 20
# pairs Na-Na Na-Cl Cl-Cl
cutvois1 0.5 4.0 0.5
