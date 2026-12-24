#ifndef PIM_H
#define PIM_H
#include <stdbool.h>
#include "md.h"
#include "cell.h"
#include "coulombic.h"

#define MAX_EXTRAPOLATE_ORDER 5
typedef struct PIMInfo{
    double                             conv_tol_ind;
    int                            min_scf_pim_iter;
    int                            max_scf_pim_iter;
    double                                  omegakO;
    int                           extrapolate_order;
    int                                        algo;
    char    allwd_algo[SIZE_ALLOWED_PIM][MAX_LEN+1];
    int                     algo_extrapolate_dipole;
    char              allwd_algo_extrapolate_dipole
       [SIZE_ALLOWED_EXTRAPOLATE_DIPOLE][MAX_LEN+1];
} PIMInfo;

void induced_moment_inner_kO(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, 
                             FieldInfo* field, ThermoInfo* thermo, PIMInfo* pim, MDInfo* md,
                             double (*mu_ind)[3], double (*ef_ext)[3]);
double get_upol(Global* simu, Ion* ions, double (*mu)[3]);
double get_rmsd_mu(size_t nion, Ion* ions, IonType* types, double (*mu)[3], double (*ef)[3]);
void extrapolate_dipole_aspc(bool ionode, size_t nion, Ion* ions, IonType* types, 
                             PIMInfo* pim, MDInfo* md, double (*mu_ind)[3] , double (*ef)[3], int key );
void get_dipoles_from_pola(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, PIMInfo* pim, MDInfo* md, double *upol, bool* cata);
void init_pim(bool ionode, char* filename, PIMInfo* pim);
void induced_moment(size_t nion, Ion* ions, IonType* types, double (*mu_ind)[3], double (*ef)[3]);
void momentpola_scf_kO_subspace(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol);
void momentpola_scf_kO_linmin(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol);
void momentpola_scf_kO_precond(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                   PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol);
void momentpola_scf_kO_precond_linmin(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                   PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol);
void moment_from_wfc(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, CoulInfo* coul, double (*mu)[3]);
#endif
