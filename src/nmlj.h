#ifndef NMLJ_H
#define NMLJ_H
#include "io.h"
#include "constants.h"
#include "thermo.h"
#include "mpiff.h"
typedef struct NmljInfo {
/* -------------------------------*/
// from input
double qlj     [NTYPEMAX][NTYPEMAX] ;
double plj     [NTYPEMAX][NTYPEMAX] ;
double epslj   [NTYPEMAX][NTYPEMAX] ;
double sigmalj [NTYPEMAX][NTYPEMAX] ;
char allwd_truncation[SIZE_ALLOWED_TRUNCATION][MAX_LEN+1]       ;
/* -------------------------------*/
// from init
double sigsq   [NTYPEMAX][NTYPEMAX] ;
double epsqp   [NTYPEMAX][NTYPEMAX] ;
double fc      [NTYPEMAX][NTYPEMAX] ;
double qtwo    [NTYPEMAX][NTYPEMAX] ;
double ptwo    [NTYPEMAX][NTYPEMAX] ;
double uc      [NTYPEMAX][NTYPEMAX] ;
double c1      [NTYPEMAX][NTYPEMAX] ;
double c2      [NTYPEMAX][NTYPEMAX] ;
// global
int  trunctype                      ;
double utail                        ; /* long range correction to energy   */
double ptail                        ; /* long range correction to pressure */
double pvtail                       ; /* long range correction to pressure */
} NmljInfo ;

typedef struct NmljInfo NmljInfo;
typedef struct ThermoInfo ThermoInfo;
typedef struct FieldInfo FieldInfo;
/* function prototypes */
void init_nmlj(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo);
void info_nmlj(bool ionode, Global* simu, NmljInfo* nmlj , IonType* types);
void engforce_nmlj_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo);
void default_nmlj(Global* simu,NmljInfo* nmlj);
#endif
