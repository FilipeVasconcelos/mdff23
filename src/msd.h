#ifndef MSD_H
#define MSD_H
#include <stdbool.h>
#include <stdio.h>
#include "global.h"
#include "config.h"
/******************************************************************************/
/*  on-the-fly mean square displacement (lmsd) and velocity auto-correlation  */
/*  function (lvacf), as msd.f90 and vacf.f90 in mdff (Fortran).              */
/*  Both are sampled every npropr md steps, after npropr_start steps.         */
/******************************************************************************/
typedef struct MSDInfo{
    int        algo;        /* 0 : otf_frenkel (order-n, Frenkel and Smit)   1 : otf_multwin (Dubbeldam 2009) */
    int        nblcel;      /* elements per block                         [default : 10]  */
    int        nblocks;     /* maximum number of blocks                   [default : 20]  */
    double     tcormax;     /* maximum correlation time (input in ps)     [default : 100] */
    double     dtime;       /* npropr * dt                                                */
    int        n;           /* number of blocks in use                                    */
    int        nmsd;        /* number of samples                                          */
    size_t     nion, ntype;
    double     *x,*y,*z;    /* [nblocks][nblcel][nion]                                    */
    double     *aver;       /* [nblocks][nblcel][ntype+1], 0 : all ions, it+1 : type it   */
    long       *cnt;        /* [nblocks][nblcel][ntype+1]                                 */
    int        *ibl;        /* [nblocks] number of samples of each block                  */
} MSDInfo;

typedef struct VacfInfo{
    int        it0;         /* period (in samples) between time origins   [default : 1]   */
    double     tdifmax;     /* maximum correlation time (input in ps)     [default : 100] */
    double     dtime;       /* npropr * dt                                                */
    int        tvacf, t0;   /* number of samples, number of time origins                  */
    int        nt0, tmax;   /* stored origins (ring), number of lags                      */
    size_t     nion;
    int        *ttv0;       /* [nt0] sample index of each origin                          */
    double     *vx0,*vy0,*vz0; /* [nt0][nion] velocities at the origins                   */
    double     *vacff;      /* [tmax] sum of v(0).v(t)                                    */
    long       *nvacf;      /* [tmax] number of origins for each lag                      */
} VacfInfo;

MSDInfo*  init_msd (bool ionode, char* filename, Global* simu, double dt, int npropr);
VacfInfo* init_vacf(bool ionode, char* filename, Global* simu, double dt, int npropr);
void msd_sample (MSDInfo* msd, Ion* ions);
void vacf_sample(VacfInfo* vacf, Ion* ions);
void write_msd  (bool ionode, MSDInfo* msd);
void write_vacf (bool ionode, VacfInfo* vacf);
void free_msd (MSDInfo* msd);
void free_vacf(VacfInfo* vacf);
#endif
