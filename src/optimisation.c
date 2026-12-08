#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <lbfgs.h>
#include "field.h"
#include "md.h"
#include "config.h"
#include "optimisation.h"
//#define DEBUG
#ifdef DEBUG
    #define DEBUG_OPT_SHOW_THERMO
#endif
/******************************************************************************/
void init_opt(bool ionode, char* filename, OptInfo* opt)
{
    opt->printflag=1;
    opt->ioptimizer=0;
    opt->period=1;
    opt->istep=0;

    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_string(ionode,fp,buffer,"opt_optimizer",&opt->ioptimizer, OPTIMIZER);
        read_double(ionode,fp,buffer,"opt_grad_tol",&opt->grad_tol);
        read_double(ionode,fp,buffer,"opt_eps_tol",&opt->eps_tol);
        read_int(ionode,fp,buffer,"opt_nconf",&opt->nconf);
        read_int(ionode,fp,buffer,"opt_printflag",&opt->printflag);
        read_int(ionode,fp,buffer,"opt_period",&opt->period);
        read_bool(ionode,fp,buffer,"opt_traj",&opt->traj);
    }
    fclosep(ionode,fp);

    //set some quantities
    opt->nmax=opt->nconf/opt->period;
    opt->kprint=1;

    info_opt(ionode,opt);
}

/******************************************************************************/
void info_opt(bool ionode, OptInfo* opt){
    if (ionode) {
        printlabel(true,"Optimisation run");
        if (opt->ioptimizer == 0 ) {
            printf("Limited memory BFGS method for large scale optimisation\n");
            printf("Author: J. Nocedal   *** July 1990 ***\n");
            printf("relative precision on the gradient : %lf\n",opt->eps_tol);
        }
        putchar('\n');
        printf("periodic boundary conditions\n");
        putchar('\n');
        printf("read configuration from file          :   TRAJFF\n");
        printf("save IS thermo. properties into file  :   ISTHFF\n");
        printf("save IS configurations into file      :   ISCFF \n");
        putchar('\n');
        printf("number of config. in TRAJFF           =    %d \n",opt->nconf);
        printf("maximum of config. to be minimized    =    %d \n",opt->nmax);
        printf("minimized every config.               =    %d \n",opt->period);

    }
}

/******************************************************************************/
double phigrad(size_t nion, Ion* ions)
{
    double phi=0.0;
    for (size_t ia = 0;ia < nion ; ia++ ) {
         phi +=  ions[ia].fx * ions[ia].fx ;
         phi +=  ions[ia].fy * ions[ia].fy ;
         phi +=  ions[ia].fz * ions[ia].fz ;
    }
    return sqrt(phi);
}


/******************************************************************************/
typedef struct Data{
    bool ionode;
    Global* simu;
    Cell* simuCell;
    Ion* ions;
    IonType* types;
    FieldInfo* field;
    MDInfo* md;
    ThermoInfo* thermo;
    OptInfo* opt;
} Data;


/******************************************************************************/
static lbfgsfloatval_t lbfgs_evaluate(
    void *instance,
    const lbfgsfloatval_t *x,
    lbfgsfloatval_t *g,
    const int n,
    const lbfgsfloatval_t step
    )
{
    Data* data=(Data*) instance;

    // reset values
    for (size_t ia = 0;ia < data->simu->nion; ia++) 
    {
        data->ions[ia].rx = x[             ia];
        data->ions[ia].ry = x[  data->simu->nion+ia];
        data->ions[ia].rz = x[2*data->simu->nion+ia];
    }
    /***************************************
            direct to cartesian
     ***************************************/
    //for(size_t ia=0; ia < data->simu->nion; ia++) {
    //    dirkar ( &data->ions[ia].rx , &data->ions[ia].ry , &data->ions[ia].rz , data->simuCell->A ) ;
   //}

    engforce(data->ionode, data->simu, data->simuCell, data->ions, data->types, data->field, data->md, data->thermo);
    /***************************************
            cartesian to direct
     ***************************************/
    //for(size_t ia=0; ia < data->simu->nion; ia++) {
    //    kardir ( &data->ions[ia].rx , &data->ions[ia].ry , &data->ions[ia].rz , data->simuCell->B ) ;
    //}
    /* Initialize the variables. */
#ifdef DEBUG_OPT_SHOW_THERMO
    info_thermo(data->ionode, 0, 0, NULL, data->simuCell, data->simu,data->field, data->md, data->thermo);
#else
    info_thermo(data->ionode, -1, 0, NULL, data->simuCell, data->simu,data->field, data->md, data->thermo);
#endif
    for (size_t ia = 0;ia < data->simu->nion ; ia++ ) {
        g[                     ia] =  - data->ions[ia].fx;
        g[  data->simu->nion + ia] =  - data->ions[ia].fy;
        g[2*data->simu->nion + ia] =  - data->ions[ia].fz;
    }
    printf("debug : evaluate %e\n",data->thermo->u_tot);
    /* the returned value must be the function whose gradient is g :
       with lreducedN u_tot is per ion while g is the total gradient */
    if (data->simu->lreducedN) return data->thermo->u_tot * (double) data->simu->nion;
    return data->thermo->u_tot;
}

/******************************************************************************/
static int lbfgs_progress(
    void *instance,
    const lbfgsfloatval_t *x,
    const lbfgsfloatval_t *g,
    const lbfgsfloatval_t fx,
    const lbfgsfloatval_t xnorm,
    const lbfgsfloatval_t gnorm,
    const lbfgsfloatval_t step,
    int n,
    int k,
    int ls
    )
{
    printf("debug : here\n");
    Data* data=(Data*) instance;
    data->opt->istep=k;
    if ( k % data->opt->kprint == 0 ) {
        printf("OPT : %-5d ", k);
        printf(FORMAT_ee(3), xnorm, gnorm, step);
        printf(FORMAT_EE(3)"\n", data->thermo->u_tot, data->thermo->pressure, phigrad(data->simu->nion,data->ions));
        data->opt->kprint = data->opt->printflag * data->opt->kprint;
    }
    if (data->opt->traj) {
            write_config(data->ionode, "OPTFF", "a", data->simu, data->simuCell, data->types, data->ions, 0, 
                         data->opt->istep-1, data->simu->type_traj, 0);
    }
    return 0;
}

/******************************************************************************/
int lbfgs_driver(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, 
                 FieldInfo* field, MDInfo* md, ThermoInfo* thermo, OptInfo* opt) 
{
    int i, ret = 0;
    lbfgsfloatval_t fx;
    lbfgsfloatval_t *x = lbfgs_malloc(3*simu->nion);
    if (x == NULL) {
        printf("ERROR: Failed to allocate a memory block for variables.\n");
        return 1;
    }
    /***************************************
            cartesian to direct
     ***************************************/
    //for(size_t ia=0; ia < simu->nion; ia++) {
    //    kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    //}
    /* Initialize the variables. */
    for (size_t ia = 0;ia < simu->nion; ia++) 
    {
        x[             ia] = ions[ia].rx;
        x[  simu->nion+ia] = ions[ia].ry;
        x[2*simu->nion+ia] = ions[ia].rz;
    }
    /* Initialize the parameters for the L-BFGS optimization. */
    lbfgs_parameter_t param;
    lbfgs_parameter_init(&param);
    param.m=5;
    param.epsilon=opt->eps_tol;
    //param.min_step=param.xtol;
    //param.linesearch = LBFGS_LINESEARCH_BACKTRACKING;
    //param.linesearch = LBFGS_LINESEARCH_BACKTRACKING_ARMIJO;
    param.linesearch = LBFGS_LINESEARCH_BACKTRACKING_WOLFE;
    //param.linesearch = LBFGS_LINESEARCH_BACKTRACKING_STRONG_WOLFE; 
    param.max_linesearch = 1000;
    //param.ftol=0.01;
    //param.gtol=0.1;
   // param.delta=1e-8;
    //param.past=6000;
    /*
        Start the L-BFGS optimization; this will invoke the callback functions
        evaluate() and progress() when necessary.
     */
    Data* data= malloc(sizeof(Data));
    data->ionode=ionode;
    data->simu=simu;
    data->simuCell=simuCell;
    data->ions=ions;
    data->types=types;
    data->field=field;
    data->md=md;
    data->thermo=thermo;
    data->opt=opt;
    ret = lbfgs(3*simu->nion, x, &fx, lbfgs_evaluate, lbfgs_progress, data, &param);
    /* Report the result. */
    /*
    LBFGS_SUCCESS = 0,
    LBFGS_CONVERGENCE = 0,
    LBFGS_STOP, 1
    LBFGS_ALREADY_MINIMIZED, 2

    LBFGSERR_UNKNOWNERROR  = -1024,
    LBFGSERR_LOGICERROR,   = -1023 
    LBFGSERR_OUTOFMEMORY,  = -1022
    LBFGSERR_CANCELED,= -1021
    LBFGSERR_INVALID_N,= -1020
    LBFGSERR_INVALID_N_SSE,= -1019
    LBFGSERR_INVALID_X_SSE,= -1018
    LBFGSERR_INVALID_EPSILON,= -1017
    LBFGSERR_INVALID_TESTPERIOD,= -1016
    LBFGSERR_INVALID_DELTA,= -1015
    LBFGSERR_INVALID_LINESEARCH,= -1014
    LBFGSERR_INVALID_MINSTEP,= -1013
    LBFGSERR_INVALID_MAXSTEP,= -1012
    LBFGSERR_INVALID_FTOL,= -1011
    LBFGSERR_INVALID_WOLFE,= -1010
    LBFGSERR_INVALID_GTOL,= -1009
    LBFGSERR_INVALID_XTOL,= -1008
    LBFGSERR_INVALID_MAXLINESEARCH,= -1007
    LBFGSERR_INVALID_ORTHANTWISE,= -1006
    LBFGSERR_INVALID_ORTHANTWISE_START,= -1005
    LBFGSERR_INVALID_ORTHANTWISE_END,= -1004
    LBFGSERR_OUTOFINTERVAL,= -1003
    LBFGSERR_INCORRECT_TMINMAX,= -1002
    LBFGSERR_ROUNDING_ERROR,= -1001
    LBFGSERR_MINIMUMSTEP,= -1000
    LBFGSERR_MAXIMUMSTEP,= -999
    LBFGSERR_MAXIMUMLINESEARCH,= -998
    LBFGSERR_MAXIMUMITERATION,= -997
    LBFGSERR_WIDTHTOOSMALL,= -996
    LBFGSERR_INVALIDPARAMETERS,= -995
    LBFGSERR_INCREASEGRADIENT,= -994
     */
    printf("L-BFGS optimization terminated with status code = %d\n", ret);
    /* pressure of the inherent structure : configurational part only
       (virial + LJ long range correction), no kinetic term from the
       velocities read in TRAJFF, as in mdff (fortran) ISTHFF */
    double p_is = thermo->pvir_lj + thermo->pvir_bhmftd + thermo->pvir_coul;
    if (field->lnmlj) p_is += field->nmlj->ptail;
    printf(" U = %f  ϕ = %lf  P = %lf\n",thermo->u_tot,phigrad(simu->nion,ions),p_is);
    /***************************************
            direct to cartesian
     ***************************************/
    //for(size_t ia=0; ia < data->simu->nion; ia++) {
    //    dirkar ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->A ) ;
    //}
    write_config(ionode, "ISCFF", "a", simu, simuCell, types, ions, simu->ftrajff, data->opt->istep, ISCFF, simu->coordff);
    lbfgs_free(x);
    return 0;
}

/******************************************************************************/
void opt_main(bool ionode, Global* simu, Cell* simuCell, 
              Ion* ions, IonType* types, FieldInfo* field, 
              MDInfo* md, ThermoInfo* thermo, OptInfo* opt)
{

    start_timer(simu->timers,OPTIMISATION);
    remove("ISCFF");
    FILE* fp=fopenp(ionode, "TRAJFF","r");
    for(size_t ic=0;ic<opt->nconf;ic++) {
        opt->kprint=1;
        printf("read configuration %zu\n",ic);
        read_next_traj(ionode, fp, simu, simuCell, ions);
        switch (opt->ioptimizer) {
            case 0: /* LBFGS */
                lbfgs_driver(ionode, simu, simuCell, ions, types, field, md, thermo, opt);
                break;
            case 1: /* SASTRY */
                printf("not implemented\n");
                break;
            case 2: /* M1QN3 */
                printf("not implemented\n");
                break;
        }
    }
    fclosep(ionode,fp);
    mesure_time(simu->timers,OPTIMISATION);
}

