#ifndef EFG_H
#define EFG_H
#include "global.h"
#include "cell.h"
#include "config.h"
#include "field.h"
#include "md.h"
#include "thermo.h"
/* ****************************************************************************/
/*  electric field gradient (EFG) of the configurations of TRAJFF (lefg),     */
/*  as calc = 'efg' of mdff (efg.f90)                                         */
/* ****************************************************************************/
typedef struct EfgInfo {
    int           ncefg; /* number of configurations read in TRAJFF (or EFGALL)    */
    bool   lefg_restart; /* read the EFG in EFGALL instead of computing them       */
    bool      lefg_stat; /* distributions of vzz, eta and U_i                      */
    double       vzzmin; /* lower bound of the vzz distribution (upper = -vzzmin)  */
    double         umin; /* lower bound of the U_i distributions (upper = -umin)   */
    double       reseta; /* resolution of the eta distribution                     */
    double       resvzz; /* resolution of the vzz distribution                     */
    double         resu; /* resolution of the U_i distributions                    */
    int nbins_eta, nbins_vzz, nbins_u;
    double  *dvzz;       /* [(ntype+1) * nbins_vzz], type 0 = all ions             */
    double  *deta;       /* [(ntype+1) * nbins_eta]                                */
    double    *du;       /* [(ntype+1) * 5 * nbins_u]                              */
} EfgInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void init_efg(bool ionode, char* filename, EfgInfo* efg);
void efg_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types,
              FieldInfo* field, MDInfo* md, ThermoInfo* thermo, EfgInfo* efg);
void efg_principal(double t[3][3], double w[3], double* eta);
#endif
