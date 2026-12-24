#ifndef VIB_H
#define VIB_H
#include "global.h"
#include "cell.h"
#include "config.h"
#include "field.h"
/* ****************************************************************************/
/*      vibrational analysis (hessian, dos, phonon bands), as mdff vib.f90    */
/* ****************************************************************************/
typedef struct VibInfo {
    int                 vibcalc; /* 0 : vib, 1 : vib+dos, 2 : vib+band, 3 : vib+fvib, 4 : vib+gmod */
    int                   nconf; /* number of configurations read in ISCFF          */
    double               resdos; /* resolution of the density of states            */
    double             omegamax; /* maximum frequency of the dos                    */
    int                  pandos; /* number of bins                                  */
    int                   ncell; /* number of conventional cells in each direction  */
    int                  nkphon; /* k-points : (nkphon+1)^3 (dos) or nkphon (band)  */
    bool          lwrite_vectff; /* write eigenvectors in VECTFF                    */
    char        path[MAX_LEN+1]; /* label of the band path                          */
    double                ks[3]; /* start of the band path (reciprocal units)       */
    double                kf[3]; /* end of the band path (reciprocal units)         */
    int                  ngconf; /* vib+gmod : configurations generated per mode    */
    double              tempmod; /* vib+gmod : temperature of the modes (K)         */
} VibInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void init_vib(bool ionode, char* filename, VibInfo* vib);
void info_vib(bool ionode, VibInfo* vib);
void vib_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, VibInfo* vib);
#endif
