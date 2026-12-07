#ifndef KSPACE_H
#define KSPACE_H
#include "constants.h"
#include "mpiff.h"
#include "ewald.h"
#include "coulombic.h"
#include "timing.h"
typedef struct Kmesh {
int                      nk; /* total number of kpoints                                          */
int                 kmax[3]; /* nb of kpts in each recip. direction in ewald sum.                */
double          *kx,*ky,*kz; /* kpoints mesh  array dimension [nk]                               */
double                  *kk; /* k module                                                         */
double                  *Ak; /* Ak quantity in ewald  exp( - kk * 0.25 / alpha2 ) / kk           */
double                *kcoe; /* kcoe quantity in ewald   2.0 * ( 1.0 / kk + 1.0 / alpha2 / 4.0 ) */
char   meshlabel[MAX_LEN+1]; /* giving a name to kmesh                                           */
double              **ckria; /* cos( k r )                                                       */
double              **skria; /* sin( k r )                                                       */
double              *rhon_R; /* Re ( charge density )                                            */
double              *rhon_I; /* Im ( charge density )                                            */
double                 *str; /* (rhonk_R*rhonk_R + rhonk_I*rhonk_I) * Ak                         */
Dec*                  kptDec; /* k-point decomposition                                            */
} Kmesh;

void init_kspace(Global* simu,Cell* simuCell, Kmesh* km, double alpha, int kES[3]);
void free_kspace(Kmesh* km);
void set_param_kmesh(Kmesh *km,Cell* simuCell, double alpha);
void reorder_kmesh(Kmesh *km);
void scale_kmesh(Kmesh *km, double alpha, double f);
void struct_fact(size_t nion, Ion* ions, Kmesh* km);
void struct_fact_rhon(Kmesh* km, Ion* ions, size_t nion, int ik, bool lqch, bool ldip, double *rhonk_R,double *rhonk_I);
void charge_density_q(Kmesh* km, Ion* ions, size_t nion, int ik);
void charge_density_mu(Kmesh* km, Ion* ions, size_t nion, int ik);
void charge_density_qmu(Kmesh* km, Ion* ions, size_t nion, int ik);
#endif
