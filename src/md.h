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
    int                 egrator; /* int version of */
    bool             lleapequi; /* true if integrator == nve-lf and nequil > 0 */
    bool       rescale_allowed;
    int  yosh_allowed[ALLWD_YOSH_PARAM];
    char allwd_integrator[ALLWD_INTEGRATOR_STR][MAX_LEN+1];
    int  allwd_rescale_integrator[ALLWD_RESCALE_INTEGRATOR];
}MDInfo;


/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
int read_md();
void init_md();
void info_md();
#endif
