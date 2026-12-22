
#ifndef CONSTANTS_H
#define CONSTANTS_H

#define MAX_LEN 256 
/* fscanf format of a word, at most MAX_LEN characters (buffers are MAX_LEN+1) */
#define STR_VALUE(x) #x
#define STR_EXPAND(x) STR_VALUE(x)
#define SCAN_WORD "%" STR_EXPAND(MAX_LEN) "s"
#define NTYPEMAX 8 
#define NPAIRSMAX 136 
#define LOWERCASE 97
/*
--------------------------------------------------
  Main constants and units definition of the code
--------------------------------------------------

Units of MDFF in input/output :
length        : angstom
energy        : eV
mass          : atomic mass unit
time          : ps
temperature   : Kelvin
pressure      : GPa
charge        : atomic charge ( proton charge )
dipole moment : Debye
efg           : V  / angstom**2
velocity      : ( atomicmassunit / eV ) ** 0.5
forces        : eV / angtrom
density       : g/cm^3

Internal units:
length        : angstom
energy        : eV
mass          : atomic mass unit
time          : angstrom * ( atomicmassunit / eV ) ** 0.5
temperature   : eV
pressure      : ( eV / angstrom**3 )
charge        : atomic charge ( proton charge )
dipole moment : angstrom * atomiccharge
efg           : atomiccharge / angstrom ** 3
velocity      : ( atomicmassunit / eV ) ** 0.5
forces        : eV / angtrom
density       : atomic mass unit / angstrom^3
1/4piepsilon0 : eV  * angstrom / atomiccharge **2 == 1.0
*/
// some units
#if defined(PHYSICAL_UNITS)
#define BOLTZ_UNIT  8.61734229648141E-05  // boltzmann constant ( energy in eV )
#define TIME_UNIT  98.2269514139276       // unit of time picosecond => angstrom * ( atomicmassunit / eV ) ** 0.5
#define PRESS_UNIT  0.00624150964712042   // GPa => internal unit of pressure (eV/A^3)
#define RHO_UNIT    1.660538782         
#define COUL_UNIT  14.3996441494161    
#elif defined(REDUCED_UNITS)
#define BOLTZ_UNIT  1.0  // boltzmann constant ( energy in eV )
#define TIME_UNIT   1.0       // unit of time picosecond => angstrom * ( atomicmassunit / eV ) ** 0.5
#define PRESS_UNIT  1.0   // GPa => internal unit of pressure (eV/A^3)
#define RHO_UNIT    1.0         
#define COUL_UNIT   1.0    
#endif

#define PI         3.14159265358979323846264338327950L
#define TPI        6.2831853071795864769252867665590057683943387987502  /* 2pi */
#define SQRT_PI    1.7724538509055160272981674833411451827975494561224  /* sqrt(pi) */

// some format
// repeat string less than 3 times
#define REP0(X) 
#define REP1(X) X 
#define REP2(X) REP1(X) X
#define REP3(X) REP2(X) X
#define REP4(X) REP3(X) X
#define REP5(X) REP4(X) X
#define REP6(X) REP5(X) X
#define REP7(X) REP6(X) X
#define REP8(X) REP7(X) X
#define REP9(X) REP8(X) X
#define REP10(X) REP9(X) X
#define REP12(X) REP9(X) REP2(X)
#define REP15(X) REP10(X) REP5(X)
#define REP(Y,X) REP##X(Y)

//simple format
#define FORMAT_SS(X) REP("%s",X) 
#define FORMAT_ZU(X) REP("%zu",X) 
#define FORMAT_DD(X) REP("%d",X) 
#define FORMAT_LF(X) REP("%lf",X) 
#define FORMAT_SF(X) REP(" ",X)
#define FORMAT_FF(X) REP("%21.12f",X)
#define FORMAT_EE(X) REP("%21.12e",X)
#define FORMAT_ff(X) REP("%16.8f",X)
#define FORMAT_ee(X) REP("%16.8e",X)
#define FORMAT_TAU(X) REP("%15.7e",X)
// ion index 3 component vector
#define FORMAT_ION     "%5s %3zu"
#define FORMAT_IONF(X) FORMAT_ION FORMAT_ee(X)"\n"
/*
--------------------------------------------------
  Main constants and units definition of the code
--------------------------------------------------

Units of MDFF in input/output :
length        : angstom
energy        : eV
mass          : atomic mass unit
time          : ps
temperature   : Kelvin
pressure      : GPa
charge        : atomic charge ( proton charge )
dipole moment : Debye
efg           : V  / angstom**2
velocity      : ( atomicmassunit / eV ) ** 0.5
forces        : eV / angtrom
density       : g/cm^3

Internal units:
length        : angstom
energy        : eV
mass          : atomic mass unit
time          : angstrom * ( atomicmassunit / eV ) ** 0.5
temperature   : eV
pressure      : ( eV / angstrom**3 )
charge        : atomic charge ( proton charge )
dipole moment : angstrom * atomiccharge
efg           : atomiccharge / angstrom ** 3
velocity      : ( atomicmassunit / eV ) ** 0.5
forces        : eV / angtrom
density       : atomic mass unit / angstrom^3
1/4piepsilon0 : eV  * angstrom / atomiccharge **2 == 1.0
*/

void gen_constants();
void reduced_units();
#endif
