#ifndef KSPACE_H
#define KSPACE_H
#include "constants.h"
#include "mpiff.h"

typedef struct KMESH {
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
DEC                  kptDec; /* k-point decomposition                                            */
} Kmesh;

void init_kspace(Kmesh* kcoul);
void free_kspace(Kmesh* kcoul);
void set_param_kmesh(KMESH *km,double alpha);
void reorder_kmesh(KMESH *km);
void struct_fact();
void struct_fact_rhon(int ik, double *q,double (*mu)[3], bool lqchtask, bool ldiptask, 
                      double *rhonk_R, double *rhonk_I);
void charge_density_q(int ik, double *q);
void charge_density_mu(int ik, double (*mu)[3]);
void charge_density_qmu(int ik, double *q, double (*mu)[3] );
#endif
