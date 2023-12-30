#ifndef MD_H
#define MD_H

#define ALLWD_YOSH_PARAM 5
#define ALLWD_INTEGRATOR_STR 3
#define ALLWD_RESCALE_INTEGRATOR 1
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
    int                 egrator; /* int version of integrator */
    bool             lleapequi; /* true if integrator == nve-lf and nequil > 0 */
    bool       rescale_allowed;
    //int  yosh_allowed[ALLWD_YOSH_PARAM]; 1 3 5 6 7 9 
    char allwd_integrator[ALLWD_INTEGRATOR_STR][MAX_LEN+1];
    int  allwd_rescale_integrator[ALLWD_RESCALE_INTEGRATOR];
    /*****************************************************************************/
    /*                  Nose-Hoover Chain related parameters                     */
    /*****************************************************************************/
    double       timesca_thermo; /* time scale of thermostat */
    double         timesca_baro; /* time scale of barostat */
    int          nhc_yosh_order; /* order of the yoshida integrator */
    int               nhc_mults; /* number of multiple timesteps  */
    int                   nhc_n; /* length of the Nose-Hoover chain */
}MDInfo;


/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
int read_md();
void init_md(bool ionode, char* filename, MDInfo* md, IonType* types);
void info_md(bool ionode, MDInfo md);
void run_md(bool ionode, Global simu, MDInfo md, Ion* ions, ThermoInfo* thermo);
#endif
