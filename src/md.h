#ifndef MD_H
#define MD_H
#include "config.h"
#include "msd.h"
#define ALLWD_YOSH_PARAM 5
typedef struct MDInfo{
    /* ****************************************************************************/
    /*                              global parameters                             */
    /* ****************************************************************************/
    int                   istep; /* current step */
    int                    npas; /* number of md steps */
    int                  nprint; /* stdout printing period */
    int                  fprint; /* osziff printing period */
    int                  cprint; /* contff printing period */
    int                  tprint; /* trajff printing period */
    int                  tstart; /* trajff starting step   */
    int                  nequil; /* equilibration interval (rescaling) */
    int                 nequilT; /* equilibration period (rescaling) */
    double                 temp; /* temperature */
    double                   dt; /* time step */
    double        tauTberendsen; /* berendsen thermostat period */
    bool                 lcsvr;  /* Stochastic velocity rescaling                          [default : false] */
    double              taucsvr; /* CSVR thermostat period */
    double            annealing; /* quench : v *= annealing at each step (as in mdff) [default : 1.0] */
    double           nuandersen; /* nvt-and : collision frequency (input in ps^-1)            */
    double        tauPberendsen; /* npe-vv  : berendsen barostat period (input in ps) [default : dt] */
    int                  setvel; /* initial velocities : 0 MaxwBoltz, 1 Uniform  [default : MaxwBoltz] */
    bool                   lmsd; /* on-the-fly mean square displacement (MSDFF)     [default : false] */
    bool                  lvacf; /* on-the-fly velocity auto-correlation (VACFFF)   [default : false] */
    int                  npropr; /* lmsd/lvacf sampled every npropr steps           [default : 1]     */
    int            npropr_start; /*             after npropr_start steps            [default : 0]     */
    MSDInfo*                msd;
    VacfInfo*              vacf;
    int                 egrator; /* int version of integrator */
    bool              lleapequi; /* nve-lf/nve-lfq with nequil > 0 : nve-vv during the equilibration, then leap-frog */
    bool        rescale_allowed;
    bool         lwrite_restart; /* write RESTART at the end of the run (as in mdff)      */
    bool           full_restart; /* start from RESTART instead of POSFF velocities         */
    int            istep_offset; /* steps already done before a restart                   */
    //int  yosh_allowed[ALLWD_YOSH_PARAM]; 1 3 5 6 7 9 
    char allwd_integrator[SIZE_ALLOWED_INTEGRATOR][MAX_LEN+1];
    int  allwd_rescale_integrator[SIZE_ALLOWED_RESCALE_INTEGRATOR];
    /*****************************************************************************/
    /*                  Nose-Hoover Chain related parameters                     */
    /*****************************************************************************/
    double       timesca_thermo; /* time scale of thermostat */
    double         timesca_baro; /* time scale of barostat */
    int          nhc_yosh_order; /* order of the yoshida integrator */
    int               nhc_mults; /* number of multiple timesteps  */
    int                   nhc_n; /* length of the Nose-Hoover chain */
    double           *vxi,  *xi; /* thermostat coordinates coupled to the particules */
    double          *vxib, *xib; /* barostat coordinates coupled to the volume */
    /*****************************************************************************/
    /*                 NPT (isotropic, Martyna-Tobias-Klein)                     */
    /*****************************************************************************/
    double                press; /* external pressure (input in GPa)             */
    double               xe, ve; /* barostat : xe = log(V/V0)/3 and its momentum */
}MDInfo;


/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void init_md(bool ionode, char* filename, Global* simu, MDInfo* md, IonType* types);
void info_md(bool ionode, bool lstatic, MDInfo* md);
void free_md(MDInfo* md);
#endif
