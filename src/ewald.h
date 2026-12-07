#ifndef EWALD_H
#define EWALD_H
#include "config.h"
#include "kspace.h"
#include "thermo.h"
typedef struct EwaldInfo{
    /* ****************************************************************************/
    /*                       EWALD SUMMATION PARAMETERS                           */
    /* ****************************************************************************/
    bool          lautoES; /* auto-determination of Ewald parameter from epsw ( accuracy) */
    bool            lsurf; /* surface term (vacuum boundary) as lsurf in mdff */
    double           epsw; /* accuracy of the ewald sum */
    double        alphaES; /*Ewald sum */
    int            kES[3]; /* kmax of ewald sum in reciprocal space */
    Kmesh*             km;
    int cc_multipole_ES_rec;
    int cc_multipole_ES_dir;
    int cc_multipole_ES_rec_pim;
    int cc_multipole_ES_dir_pim;
} EwaldInfo ; 

extern double     *efia;  /* electric field at ion position */
extern double    *efgia;  /* electric field gradient at ion position */


extern double      *qia;  /* charge     at ion */
extern double     *muia;  /* dipole     at ion */
extern double  *thetaia;  /* quadrupole at ion */



/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void free_ewald(EwaldInfo* ewald);
void init_ewald(bool ionode, char* filename, Global* simu, Cell* simuCell, EwaldInfo* ewald);
void info_ewald(EwaldInfo* ewald, Global* simu, Cell* simuCell);
void set_autoES(bool ionode, Global* simu, Cell* simuCell, EwaldInfo* ewald);

void multipole_ES(bool ionode,Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                  double* u_coul, double (*ef)[3],
                  bool do_forces, bool do_stress, bool do_ef, bool do_efg, bool do_dir, bool do_rec, 
                  bool inpim, bool update_sfr);

void multipole_ES_dir(Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, 
                      double *u_dir  , double (*ef_dir)[3], double (*efg_dir)[3][3],
                      double *fx_dir, double *fy_dir, double *fz_dir , double tau_dir[3][3],
                      bool do_forces, bool do_stress, bool do_ef, bool do_efg);

void multipole_ES_rec(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, 
                      double *u_rec  , double (*ef_rec)[3], double (*efg_rec)[3][3],
                      double *fx_rec, double *fy_rec, double *fz_rec , double tau_rec[3][3],
                      bool do_forces, bool do_stress, bool do_ef, bool do_efg);

#endif
