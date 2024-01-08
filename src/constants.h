
#ifndef CONSTANTS_H
#define CONSTANTS_H

#define MAX_LEN 256 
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
#define BOLTZ_UNIT  8.61734229648141E-05  // boltzmann constant ( energy in eV )
#define TIME_UNIT  98.2269514139276       // unit of time picosecond => angstrom * ( atomicmassunit / eV ) ** 0.5
#define PRESS_UNIT  0.00624150964712042   // GPa => internal unit of pressure (eV/A^3)
#define RHO_UNIT    1.660538782         
#define COUL_UNIT   14.3996441494161    

//#define PI         3.1415926535897932384626433832795028841971693993751 /* pi  */
#define PI         3.14159265358979323846264338327950L
#define TPI        6.2831853071795864769252867665590057683943387987502  /* 2pi */
#define SQRT_PI    1.7724538509055160272981674833411451827975494561224  /* sqrt(pi) */

// some format
#define xx " "
#define xx3 "   "
#define xx6 xx3 xx3
#define xx9 xx6 xx xx
#define xx11 xx9 xx3
#define ff "%16.8f "
#define ee "%16.8e "
#define FF "%19.12f "
#define EE "%19.12e "
#define EE2 "%19.12e %19.12e "
#define ff3 "%16.8f %16.8f %16.8f "
#define ee3 "%16.8e %16.8e %16.8e "
#define FF3 "%19.12f %19.12f %19.12f "
#define EE3 "%19.12e %19.12e %19.12e "
#define ff5 "%16.8f %16.8f %16.8f %16.8f %16.8f "
#define ee6 ee3 ee3
#define ee9 ee6 ee3
#define tt3 "%14.7e %14.7e %14.7e "
// ion index 3 component vector
#define ionfee3 "%-3s %3zu"ee3"\n"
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
