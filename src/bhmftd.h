#ifndef BHMFTD_H
#define BHMFTD_H
#include <stdbool.h>
#include "constants.h"
typedef struct BhmftdInfo {
/* -------------------------------*/
// from input 
double Abhmftd  [NTYPEMAX][NTYPEMAX] ;
double Bbhmftd  [NTYPEMAX][NTYPEMAX] ;
double Cbhmftd  [NTYPEMAX][NTYPEMAX] ;
double Dbhmftd  [NTYPEMAX][NTYPEMAX] ;
double BDbhmftd [NTYPEMAX][NTYPEMAX] ;
double D24bhmft [NTYPEMAX][NTYPEMAX] ; /* short-range wall D24 / r^24 (eV A^24, CHIK)                        */
bool   lsmooth_bhmft                 ; /* shift + smoothing (V(r)-V(rc)) exp(-gamma2/(r-rc)^2) (CHIK)        */
double gamma2_bhmft                  ; /* gamma^2 of the smoothing function (A^2)                            */
/* -------------------------------*/
// from init
// global 
double ucut     [NTYPEMAX][NTYPEMAX] ; /* V(rc) used by the shift */
int    trunctyp                      ;  
double utail                         ; /* long range correction to energy   */
double ptail                         ; /* long range correction to pressure */
bool  damping ; // is bhmftd (with damping)
} BhmftdInfo;

/* function prototypes */
void init_bhmftd(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo); 
void info_bhmftd(bool ionode, Global* simu, BhmftdInfo* bhmftd , IonType* types);
void engforce_bhmftd_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) ;
void default_bhmftd(Global* simu,BhmftdInfo* bhmftd);
#endif
