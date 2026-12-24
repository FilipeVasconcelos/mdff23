#ifndef VOIS1_H
#define VOIS1_H
#include <stdbool.h>
#include "constants.h"
#include "global.h"
#include "cell.h"
#include "config.h"
/* ****************************************************************************/
/*                              global parameters                             */
/* ****************************************************************************/
typedef struct VoisInfo {
    int                                 nconf; /* number of configurations read in TRAJFF       */
    int                             vois1algo; /* 0 fixed , 1 sann                               */
    double         cutvois1[NTYPEMAX][NTYPEMAX]; /* cut-off of the first neighbours (fixed)      */
    int                                 nbmax; /* largest number of neighbours in DTNBFF         */
    long*                                 dib; /* distribution of Nb : (ntype+1) x (nbmax+1)     */
} VoisInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void init_vois1(bool ionode, char* filename, Global* simu, VoisInfo* vois);
void vois1_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, VoisInfo* vois);
int  sann_nb(size_t ia, double* dsort, int ncand);
#endif
