#ifndef MORSE_H
#define MORSE_H
#include <stdbool.h>
#include "constants.h"
/* Morse potential (as lmorse in mdff) :                                      */
/*   V(r) = eps [ exp(-2 rho (r - sigma)) - 2 exp(-rho (r - sigma)) ]          */
/* eps : well depth (eV), sigma : position of the minimum (A), rho (A^-1),     */
/* cut at cutshortrange without shift                                         */
typedef struct MorseInfo {
double epsmor   [NTYPEMAX][NTYPEMAX] ;
double sigmamor [NTYPEMAX][NTYPEMAX] ;
double rhomor   [NTYPEMAX][NTYPEMAX] ;
} MorseInfo;

/* function prototypes */
void init_morse(bool ionode, char* filename, Global* simu, IonType* types, FieldInfo* field);
void info_morse(bool ionode, Global* simu, MorseInfo* morse, IonType* types);
void engforce_morse_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo);
#endif
