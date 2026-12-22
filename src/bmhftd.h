#ifndef BMHFTD_H
#define BMHFTD_H
#include <stdbool.h>
#include "constants.h"
typedef struct BmhftdInfo {
/* -------------------------------*/
// from input 
double Abmhftd  [NTYPEMAX][NTYPEMAX] ;
double Bbmhftd  [NTYPEMAX][NTYPEMAX] ;
double Cbmhftd  [NTYPEMAX][NTYPEMAX] ;
double Dbmhftd  [NTYPEMAX][NTYPEMAX] ;
double BDbmhftd [NTYPEMAX][NTYPEMAX] ;
double D24bmhft [NTYPEMAX][NTYPEMAX] ; /* short-range wall D24 / r^24 (eV A^24, CHIK)                        */
bool   lsmooth_bmhft                 ; /* shift + smoothing (V(r)-V(rc)) exp(-gamma2/(r-rc)^2) (CHIK)        */
double gamma2_bmhft                  ; /* gamma^2 of the smoothing function (A^2)                            */
/* -------------------------------*/
// from init
// global 
double ucut     [NTYPEMAX][NTYPEMAX] ; /* V(rc) used by the shift */
int    trunctyp                      ;  
double utail                         ; /* long range correction to energy   */
double ptail                         ; /* long range correction to pressure */
bool  damping ; // is bmhftd (with damping)
} BmhftdInfo;

/* function prototypes */
void init_bmhftd(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo); 
void info_bmhftd(bool ionode, Global* simu, BmhftdInfo* bmhftd , IonType* types);
void engforce_bmhftd_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) ;
void default_bmhftd(Global* simu,BmhftdInfo* bmhftd);
#endif
