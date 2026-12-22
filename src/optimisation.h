#ifndef OPT_H
#define OPT_H
#include "global.h"
typedef struct OptInfo {
    int               ioptimizer; /* int version of optimizer */  
    int                  ioptvar; /* relaxed variables : 0 pos, 1 cel, 2 all */
    int                   ncycle; /* max number of pos/cel cycles (opt_var all) */
    int                    nconf; /* number of configuration  */
    int                printflag;
    int                   kprint;
    int                   period;
    int                     nmax;
    int                    istep; /* current step in optimisation */
    double              grad_tol; /* gradient stop criterion  */
    double               eps_tol; /* espilon stop criterion  */
    bool                    traj;
    char allwd_optimizer[SIZE_ALLOWED_OPTIMIZER][MAX_LEN+1];

} OptInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void opt_main(bool ionode, Global* simu, Cell* simuCell, 
              Ion* ions, IonType* types, FieldInfo* field, 
              MDInfo* md, ThermoInfo* thermo, OptInfo* opt);
void init_opt(bool ionode, char* filename, OptInfo* opt);
void info_opt(bool ionode, OptInfo* opt);
#endif
