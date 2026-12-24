#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <lbfgs.h>
#include "control.h"
#include "constants.h"
#include "field.h"
#include "md.h"
#include "config.h"
#include "kspace.h"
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
    opt->ioptvar=0;
    opt->period=1;
    opt->istep=0;
    opt->ncycle=20;
    opt->traj=false;
    opt->nconf=0;
    opt->eps_tol=1e-5; // as mdff (epsrel_lbfgs)
    opt->grad_tol=0.0;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_string(ionode,fp,buffer,"opt_optimizer",&opt->ioptimizer, OPTIMIZER);
        read_string(ionode,fp,buffer,"opt_var",&opt->ioptvar, OPTVAR);
        read_double(ionode,fp,buffer,"opt_grad_tol",&opt->grad_tol);
        read_double(ionode,fp,buffer,"opt_eps_tol",&opt->eps_tol);
        read_int(ionode,fp,buffer,"opt_nconf",&opt->nconf);
        read_int(ionode,fp,buffer,"opt_printflag",&opt->printflag);
        read_int(ionode,fp,buffer,"opt_period",&opt->period);
        read_int(ionode,fp,buffer,"opt_ncycle",&opt->ncycle);
        read_bool(ionode,fp,buffer,"opt_traj",&opt->traj);
    }
    fclosep(ionode,fp);

    /* the cell is only relaxed with lbfgs */
    if ( (opt->ioptvar != 0) && (opt->ioptimizer != 0) ) {
        pError("opt_var cel or all needs opt_optimizer lbfgs\n");
        exit(-1);
    }
    if ( (opt->nconf <= 0) || (opt->period <= 0) ) {
        pError("opt : opt_nconf and opt_period must be > 0\n");
        exit(1);
    }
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
        if (opt->ioptimizer == 1 ) {
            printf("conjugate gradient, line minimizations via cubic extrapolation of the potential\n");
            printf("Author: S. Sastry\n");
        }
        if (opt->ioptvar == 0) printf("relaxed variables : positions (fixed cell)\n");
        if (opt->ioptvar == 1) printf("relaxed variables : cell (9 strain components, fixed reduced coordinates, P = 0)\n");
        if (opt->ioptvar == 2) {
            printf("relaxed variables : positions then cell, alternated\n");
            printf("maximum number of cycles              =    %d \n",opt->ncycle);
        }
        putchar('\n');
        printf("periodic boundary conditions\n");
        putchar('\n');
        printf("read configuration from file          :   TRAJFF\n");
        printf("save IS configurations into file      :   ISCFF \n");
        if (opt->traj) printf("save each iteration into file         :   OPTFF \n");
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
    int       var;       /* 0 positions, 1 cell                        */
    double    A0[3][3];  /* reference cell   (cell relaxation)         */
    double*   r0;        /* reference positions (cell relaxation)      */
    double    Omega0;    /* reference volume                           */
    double    utail0, ptail0, pvtail0; /* LJ tail at reference volume  */
} Data;

/******************************************************************************/
/* energy and forces of the current configuration ; returns u_tot (per ion  */
/* with lreducedN, as printed)                                               */
/******************************************************************************/
static double energy(Data* data){
    if (data->simu->lverletList) gen_pbc_verletlist(data->ionode, data->simu, data->simuCell, data->ions, data->field);
    engforce(data->ionode, data->simu, data->simuCell, data->ions, data->types, data->field, data->md, data->thermo);
#ifdef DEBUG_OPT_SHOW_THERMO
    info_thermo(data->ionode, 0, 0, NULL, data->simuCell, data->simu,data->field, data->md, data->thermo);
#else
    info_thermo(data->ionode, -1, 0, NULL, data->simuCell, data->simu,data->field, data->md, data->thermo);
#endif
    return data->thermo->u_tot;
}

/******************************************************************************/
/* cell relaxation : homogeneous deformation M = 1 + eps of the reference   */
/* cell and positions, a_i = M a0_i , r = M r0 (reduced coordinates kept)    */
/******************************************************************************/
static void set_strain(Data* data, const double* eps){
    Cell* C=data->simuCell;
    double M[3][3];
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) M[a][b] = (a==b ? 1.0 : 0.0) + eps[3*a+b];
    /* lattice vectors are the rows of A */
    for (int i=0;i<3;i++) for (int k=0;k<3;k++) {
        C->A[i][k] = M[k][0]*data->A0[i][0] + M[k][1]*data->A0[i][1] + M[k][2]*data->A0[i][2];
    }
    lattice(C);
    data->simu->rhoN = (double) data->simu->nion * C->inveOmega;
    size_t n=data->simu->nion;
    for (size_t ia=0;ia<n;ia++){
        double x=data->r0[ia], y=data->r0[n+ia], z=data->r0[2*n+ia];
        data->ions[ia].rx = M[0][0]*x + M[0][1]*y + M[0][2]*z;
        data->ions[ia].ry = M[1][0]*x + M[1][1]*y + M[1][2]*z;
        data->ions[ia].rz = M[2][0]*x + M[2][1]*y + M[2][2]*z;
    }
    /* Ewald k vectors and LJ tail follow the cell */
    if (data->field->lcoulombic) {
        set_param_kmesh(data->field->ewald->km, C, data->field->ewald->alphaES);
        reorder_kmesh(data->field->ewald->km);
    }
    if (data->field->lnmlj) {
        double f = data->Omega0 * C->inveOmega;
        data->field->nmlj->utail  = data->utail0  * f;
        data->field->nmlj->ptail  = data->ptail0  * f*f;
        data->field->nmlj->pvtail = data->pvtail0 * f*f;
    }
}

/******************************************************************************/
/* gradient of the total energy (eV) with respect to M = 1 + eps            */
/* dE/deta_ab = - Omega tau_ab - utail delta_ab for a small strain eta of the */
/* current configuration, dE/dM = (dE/deta) M^-T                              */
/******************************************************************************/
static void strain_gradient(Data* data, const double* eps, double* g){
    Cell* C=data->simuCell;
    ThermoInfo* th=data->thermo;
    double W[3][3], M[3][3], Minv[3][3];
    double utail = (data->field->lnmlj) ? data->field->nmlj->utail : 0.0;
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) {
        double tau = th->tau_lj[a][b] + th->tau_bmhftd[a][b] + th->tau_morse[a][b] + th->tau_coul[a][b]; /* GPa */
        W[a][b] = - tau * PRESS_UNIT * C->Omega - (a==b ? utail : 0.0);
        M[a][b] = (a==b ? 1.0 : 0.0) + eps[3*a+b];
    }
    double det = M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
               - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
               + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    Minv[0][0] =  (M[1][1]*M[2][2]-M[1][2]*M[2][1])/det;
    Minv[0][1] = -(M[0][1]*M[2][2]-M[0][2]*M[2][1])/det;
    Minv[0][2] =  (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det;
    Minv[1][0] = -(M[1][0]*M[2][2]-M[1][2]*M[2][0])/det;
    Minv[1][1] =  (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det;
    Minv[1][2] = -(M[0][0]*M[1][2]-M[0][2]*M[1][0])/det;
    Minv[2][0] =  (M[1][0]*M[2][1]-M[1][1]*M[2][0])/det;
    Minv[2][1] = -(M[0][0]*M[2][1]-M[0][1]*M[2][0])/det;
    Minv[2][2] =  (M[0][0]*M[1][1]-M[0][1]*M[1][0])/det;
    for (int a=0;a<3;a++) for (int c=0;c<3;c++) {
        g[3*a+c] = W[a][0]*Minv[c][0] + W[a][1]*Minv[c][1] + W[a][2]*Minv[c][2];
    }
}

/******************************************************************************/
static void write_optff(Data* data){
    if (data->opt->traj) {
        write_config(data->ionode, "OPTFF", "a", data->simu, data->simuCell, data->types, data->ions, 0,
                     data->opt->istep, data->simu->type_traj, 0);
    }
}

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
    size_t nion=data->simu->nion;

    if (data->var == 0) {
        for (size_t ia = 0;ia < nion; ia++)
        {
            data->ions[ia].rx = x[       ia];
            data->ions[ia].ry = x[  nion+ia];
            data->ions[ia].rz = x[2*nion+ia];
        }
    }
    else set_strain(data, x);

    energy(data);

    if (data->var == 0) {
        for (size_t ia = 0;ia < nion ; ia++ ) {
            g[       ia] =  - data->ions[ia].fx;
            g[  nion+ia] =  - data->ions[ia].fy;
            g[2*nion+ia] =  - data->ions[ia].fz;
        }
    }
    else strain_gradient(data, x, g);
    /* the returned value must be the function whose gradient is g :
       with lreducedN u_tot is per ion while g is the total gradient */
    if (data->simu->lreducedN) return data->thermo->u_tot * (double) nion;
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
    Data* data=(Data*) instance;
    data->opt->istep++;
    if ( data->ionode && (k % data->opt->kprint == 0) ) {
        printf("OPT : %-5d ", k);
        printf(FORMAT_ee(3), xnorm, gnorm, step);
        printf(FORMAT_EE(3)"\n", data->thermo->u_tot, data->thermo->pressure, phigrad(data->simu->nion,data->ions));
        data->opt->kprint = data->opt->printflag * data->opt->kprint;
    }
    write_optff(data);
    return 0;
}

/******************************************************************************/
/* one L-BFGS minimisation of the positions (var 0) or of the cell (var 1)  */
/******************************************************************************/
static int lbfgs_run(Data* data, int var)
{
    Global* simu=data->simu;
    int n = (var == 0) ? 3*simu->nion : 9;
    int ret = 0;
    lbfgsfloatval_t fx;
    lbfgsfloatval_t *x = lbfgs_malloc(n);
    if (x == NULL) {
        printf("ERROR: Failed to allocate a memory block for variables.\n");
        return 1;
    }
    data->var=var;
    data->opt->kprint=1;
    if (var == 0) {
        for (size_t ia = 0;ia < simu->nion; ia++)
        {
            x[             ia] = data->ions[ia].rx;
            x[  simu->nion+ia] = data->ions[ia].ry;
            x[2*simu->nion+ia] = data->ions[ia].rz;
        }
    }
    else {
        /* the reference is the current configuration : eps = 0 */
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) data->A0[i][j]=data->simuCell->A[i][j];
        for (size_t ia = 0;ia < simu->nion; ia++) {
            data->r0[             ia] = data->ions[ia].rx;
            data->r0[  simu->nion+ia] = data->ions[ia].ry;
            data->r0[2*simu->nion+ia] = data->ions[ia].rz;
        }
        data->Omega0=data->simuCell->Omega;
        if (data->field->lnmlj) {
            data->utail0  = data->field->nmlj->utail;
            data->ptail0  = data->field->nmlj->ptail;
            data->pvtail0 = data->field->nmlj->pvtail;
        }
        for (int i=0;i<9;i++) x[i]=0.0;
    }
    /* Initialize the parameters for the L-BFGS optimization. */
    lbfgs_parameter_t param;
    lbfgs_parameter_init(&param);
    param.m=5;
    param.epsilon=data->opt->eps_tol;
    param.linesearch = LBFGS_LINESEARCH_BACKTRACKING_WOLFE;
    param.max_linesearch = 1000;
    /*
        Start the L-BFGS optimization; this will invoke the callback functions
        evaluate() and progress() when necessary.
     */
    ret = lbfgs(n, x, &fx, lbfgs_evaluate, lbfgs_progress, data, &param);
    /* the last evaluation may be a rejected trial point of the line search :
       set the variables to the solution and recompute energy and forces    */
    lbfgsfloatval_t *g = lbfgs_malloc(n);
    lbfgs_evaluate(data, x, g, n, 0.0);
    lbfgs_free(g);
    if (data->ionode) {
        if (var == 0) printf("L-BFGS (positions) terminated with status code = %d\n", ret);
        else          printf("L-BFGS (cell) terminated with status code = %d\n", ret);
    }
    lbfgs_free(x);
    return ret;
}

/******************************************************************************/
/* sastry : one dimensional search along xi                                 */
/* energy (pot) and directional derivative f1d = - F.xi at r + x xi ; the   */
/* positions are restored, the forces are those of the displaced positions  */
/******************************************************************************/
static void eforce1d(Data* data, double x, double* pot, double* f1d,
                     double* xix, double* xiy, double* xiz, double* rs, int* neng){
    size_t n=data->simu->nion;
    Ion* ions=data->ions;
    for (size_t ia=0;ia<n;ia++){
        rs[ia]=ions[ia].rx; rs[n+ia]=ions[ia].ry; rs[2*n+ia]=ions[ia].rz;
        ions[ia].rx += x*xix[ia];
        ions[ia].ry += x*xiy[ia];
        ions[ia].rz += x*xiz[ia];
    }
    *pot = energy(data);
    (*neng)++;
    double f=0.0;
    for (size_t ia=0;ia<n;ia++){
        ions[ia].rx=rs[ia]; ions[ia].ry=rs[n+ia]; ions[ia].rz=rs[2*n+ia];
        f += ions[ia].fx*xix[ia] + ions[ia].fy*xiy[ia] + ions[ia].fz*xiz[ia];
    }
    *f1d = -f;
}

/******************************************************************************/
/* sastry : search direction = steepest descent (forces), normalised        */
/******************************************************************************/
static void sastry_reset_direction(size_t n, Ion* ions, double* gx, double* gy, double* gz,
                                   double* hx, double* hy, double* hz,
                                   double* xix, double* xiy, double* xiz){
    double umag=0.0;
    for (size_t ja=0;ja<n;ja++){
        gx[ja]=ions[ja].fx; gy[ja]=ions[ja].fy; gz[ja]=ions[ja].fz;
        hx[ja]=gx[ja];      hy[ja]=gy[ja];      hz[ja]=gz[ja];
        xix[ja]=hx[ja];     xiy[ja]=hy[ja];     xiz[ja]=hz[ja];
        umag += xix[ja]*xix[ja] + xiy[ja]*xiy[ja] + xiz[ja]*xiz[ja];
    }
    umag=sqrt(umag);
    for (size_t ja=0;ja<n;ja++){
        xix[ja]/=umag; xiy[ja]/=umag; xiz[ja]/=umag;
    }
}

/******************************************************************************/
/* sastry : conjugate gradient, line minimizations via cubic extrapolation  */
/* of the potential. Determines the inherent structure via unconstrained    */
/* optimization. Author: S. Sastry, adapted for mdff by FMV (opt.f90).      */
/* returns the number of iterations, neng = number of energy evaluations    */
/******************************************************************************/
static int sastry(Data* data, int* neng)
{
    size_t n=data->simu->nion;
    Ion* ions=data->ions;
    double *gx=malloc(n*sizeof(double)), *gy=malloc(n*sizeof(double)), *gz=malloc(n*sizeof(double));
    double *hx=malloc(n*sizeof(double)), *hy=malloc(n*sizeof(double)), *hz=malloc(n*sizeof(double));
    double *xix=malloc(n*sizeof(double)), *xiy=malloc(n*sizeof(double)), *xiz=malloc(n*sizeof(double));
    double *rs=malloc(3*n*sizeof(double));

    const double ftol = 2.2250738585072014e-308; /* tiny(1.0_dp) */
    const double epsilon = 1.0e-14;
    const int itmax = 10000;
    int nstep = 0, iter = 0, kl = 1;
    double u_tot, ukeep, x0, u0, f1_dp, x1, u1, f1d1, uprev, dx, dx2, dx3;
    double xsol = 0.0, f1ds, uppcub, u3pcub, x1sol, x2sol, curv1, curv2, u2;
    double u2pdis, adx, dd1, dd2, gg, dgg, gam, umag, phig;
    double ds = 0.2, dutol = 1.0e-12;

    u_tot = energy(data);
    (*neng)++;
    sastry_reset_direction(n, ions, gx, gy, gz, hx, hy, hz, xix, xiy, xiz);

    for (int its=1; its<=itmax; its++) {

        data->opt->istep=its;
        write_optff(data);

        phig=0.0;
        for (size_t ia=0;ia<n;ia++) phig += ions[ia].fx*ions[ia].fx + ions[ia].fy*ions[ia].fy + ions[ia].fz*ions[ia].fz;
        if ( data->ionode && (its % kl == 0) ) {
            printf("OPT : %-5d %6d "FORMAT_EE(2)"\n", its, nstep, phig, u_tot);
            kl = data->opt->printflag * kl;
        }

        iter = its;
        ukeep = u_tot;
        x0 = 0.0;
        u0 = u_tot;
        f1_dp = 0.0;
        for (size_t ia=0;ia<n;ia++) f1_dp += ions[ia].fx*xix[ia] + ions[ia].fy*xiy[ia] + ions[ia].fz*xiz[ia];
        f1_dp = -f1_dp;

        /* reset search direction to steepest descent direction */
        if (f1_dp >= 0.0) {
            if (data->ionode) printf("RESETTING SEARCH DIRECTION\n");
            sastry_reset_direction(n, ions, gx, gy, gz, hx, hy, hz, xix, xiy, xiz);
            ukeep = u_tot;
            x0 = 0.0;
            u0 = u_tot;
            f1_dp = 0.0;
            for (size_t ia=0;ia<n;ia++) f1_dp += ions[ia].fx*xix[ia] + ions[ia].fy*xiy[ia] + ions[ia].fz*xiz[ia];
            f1_dp = -f1_dp;
        }

        x1 = ds;
        eforce1d(data, x1, &u1, &f1d1, xix, xiy, xiz, rs, neng);
        nstep = 0;
        uprev = fmin(u1, u0);

        while (1) { /* line search (label 777 in mdff) */
            nstep++;
            dx = x1 - x0;
            dx2 = dx*dx;
            dx3 = dx*dx2;

            if (nstep > 100) {
                if ( fmin(u0, u1) > ukeep ) {
                    goto finish; /* Eis = u0 in mdff : no lower energy found */
                }
                if (u0 < u1) {
                    eforce1d(data, x0, &u0, &f1_dp, xix, xiy, xiz, rs, neng);
                    xsol = x0;
                    u_tot = u0;
                    f1ds = f1_dp;
                }
                else {
                    xsol = x1;
                    u_tot = u1;
                    f1ds = f1d1;
                }
                for (size_t ia=0;ia<n;ia++){
                    ions[ia].rx += xsol*xix[ia];
                    ions[ia].ry += xsol*xiy[ia];
                    ions[ia].rz += xsol*xiz[ia];
                }
                break;
            }

            if (f1_dp*f1d1 < 0.0) {
                /* minimum bracketed : cubic interpolation */
                uppcub = (2.0/dx2) * (3.0*(u1 - u0) - (f1d1 + 2.0*f1_dp)*dx);
                u3pcub = (-12.0/dx3) * ((u1 - u0) - (f1d1 + f1_dp)*(dx/2.0));
                x1sol = (-uppcub + sqrt(uppcub*uppcub - 2.0*u3pcub*f1_dp)) / u3pcub;
                x2sol = (-uppcub - sqrt(uppcub*uppcub - 2.0*u3pcub*f1_dp)) / u3pcub;
                curv1 = uppcub + u3pcub*x1sol;
                curv2 = uppcub + u3pcub*x2sol;
                if (curv1 > 0.0) xsol = x1sol + x0;
                if (curv2 > 0.0) xsol = x2sol + x0;
            }
            else {
                /* extrapolation */
                u2pdis = (f1d1 - f1_dp)/(x1 - x0);
                adx = fabs(x1 - x0);
                if (u2pdis > 0.0) {
                    xsol = x0 - f1_dp/u2pdis;
                    if (fabs(xsol - x0) > 3.0*adx) xsol = x0 + 3.0*adx;
                }
                else xsol = x0 + 1.50*adx;
            }

            /* make sure u2 is not > ukeep */
            eforce1d(data, xsol, &u2, &f1ds, xix, xiy, xiz, rs, neng);
            while (u2 > ukeep) {
                xsol = x0 + (xsol - x0)/2.0;
                eforce1d(data, xsol, &u2, &f1ds, xix, xiy, xiz, rs, neng);
            }

            if (fabs((uprev - u2)/u2) < dutol) {
                for (size_t ia=0;ia<n;ia++){
                    ions[ia].rx += xsol*xix[ia];
                    ions[ia].ry += xsol*xiy[ia];
                    ions[ia].rz += xsol*xiz[ia];
                }
                u_tot = u2;
                ds = xsol;
                if (xsol <= 1.0e-8) ds = 1.0e-8;
                break;
            }

            if (f1_dp*f1d1 < 0.0) {
                if (f1_dp*f1ds <= 0.0) { x1 = xsol; u1 = u2; f1d1 = f1ds; }
                else                   { x0 = xsol; u0 = u2; f1_dp = f1ds; }
            }
            else {
                /* next pick x0 to be lowest x with negative f */
                if (u1 < u0) { x0 = x1; u0 = u1; f1_dp = f1d1; }
                x1 = xsol; u1 = u2; f1d1 = f1ds;
            }
            uprev = fmin(u0, u1);
        }

        /* label 676 in mdff : convergence test */
        dd1 = 2.0*fabs(ukeep - u_tot);
        dd2 = ftol*(fabs(ukeep) + fabs(u_tot) + epsilon);
        if (dd1 <= dd2) {
            u_tot = energy(data);
            (*neng)++;
            phig=0.0;
            for (size_t ia=0;ia<n;ia++) phig += ions[ia].fx*ions[ia].fx + ions[ia].fy*ions[ia].fy + ions[ia].fz*ions[ia].fz;
            if (data->ionode) {
                printf("OPT : %-5d %6d "FORMAT_EE(2)"\n", its, nstep, phig, u_tot);
                printf("minimum reached in %5d iterations\n", its);
            }
            goto finish;
        }
        else if (fabs(1.0 - u_tot/ukeep) < dutol) dutol = fabs(1.0 - u_tot/ukeep);

        /* forces at the new positions are those of the last eforce1d call   */
        /* at xsol (as in mdff) : new conjugate direction                    */
        gg = 0.0;
        dgg = 0.0;
        for (size_t ja=0;ja<n;ja++){
            xix[ja] = -ions[ja].fx; xiy[ja] = -ions[ja].fy; xiz[ja] = -ions[ja].fz;
            gg  += gx[ja]*gx[ja] + gy[ja]*gy[ja] + gz[ja]*gz[ja];
            dgg += (xix[ja] + gx[ja])*xix[ja] + (xiy[ja] + gy[ja])*xiy[ja] + (xiz[ja] + gz[ja])*xiz[ja];
        }
        if (gg == 0.0) goto finish;
        gam = dgg/gg;
        umag = 0.0;
        for (size_t ja=0;ja<n;ja++){
            gx[ja] = -xix[ja]; gy[ja] = -xiy[ja]; gz[ja] = -xiz[ja];
            hx[ja] = gx[ja] + gam*hx[ja];
            hy[ja] = gy[ja] + gam*hy[ja];
            hz[ja] = gz[ja] + gam*hz[ja];
            xix[ja] = hx[ja]; xiy[ja] = hy[ja]; xiz[ja] = hz[ja];
            umag += xix[ja]*xix[ja] + xiy[ja]*xiy[ja] + xiz[ja]*xiz[ja];
        }
        umag = sqrt(umag);
        for (size_t ja=0;ja<n;ja++){ xix[ja]/=umag; xiy[ja]/=umag; xiz[ja]/=umag; }
    }

finish:
    free(gx); free(gy); free(gz);
    free(hx); free(hy); free(hz);
    free(xix); free(xiy); free(xiz);
    free(rs);
    return iter;
}

/******************************************************************************/
/* pressure of the inherent structure : configurational part only (virial  */
/* + LJ long range correction), no kinetic term from the velocities read in */
/* TRAJFF, as in mdff (fortran) ISTHFF                                       */
/******************************************************************************/
static double p_conf(FieldInfo* field, ThermoInfo* thermo){
    double p = thermo->pvir_lj + thermo->pvir_bmhftd + thermo->pvir_morse + thermo->pvir_coul;
    if (field->lnmlj) p += field->nmlj->ptail;
    return p;
}

/******************************************************************************/
void opt_main(bool ionode, Global* simu, Cell* simuCell, 
              Ion* ions, IonType* types, FieldInfo* field, 
              MDInfo* md, ThermoInfo* thermo, OptInfo* opt)
{

    start_timer(simu->timers,OPTIMISATION);
    remove("ISCFF");
    if (opt->traj) remove("OPTFF");
    Data data;
    data.ionode=ionode;
    data.simu=simu;
    data.simuCell=simuCell;
    data.ions=ions;
    data.types=types;
    data.field=field;
    data.md=md;
    data.thermo=thermo;
    data.opt=opt;
    data.var=0;
    data.r0=malloc(3*simu->nion*sizeof(double));

    /* ISTHFF : energy of the inherent structures (as mdff), read by vib+fvib */
    FILE* fth = NULL;
    if (ionode) {
        fth=fopen("ISTHFF","w");
        fprintf(fth,"#neng: evaluation of force ; energies in eV, pressures (configurational) in GPa\n");
        fprintf(fth,"%8s%20s%20s%20s%8s%8s%20s%20s\n","# config","eIS","grad","Pres","Iter","Neng","u_initial","Press_initial");
    }
    FILE* fp=fopenp(ionode, "TRAJFF","r");
    for(size_t ic=0;ic<opt->nconf;ic++) {
        opt->kprint=1;
        opt->istep=0;
        if (ionode) printf("read configuration %zu\n",ic);
        read_next_traj(ionode, fp, simu, simuCell, ions);
        double u0 = energy(&data);
        double p0 = p_conf(field, thermo);
        if (ionode) printf("initial energy & pressure (GPa) = %f %f\n", u0, p0);
        int neng=0, iter=0;
        switch (opt->ioptimizer) {
            case 0: /* LBFGS */
                if (opt->ioptvar == 0) lbfgs_run(&data, 0);
                else if (opt->ioptvar == 1) lbfgs_run(&data, 1);
                else {
                    /* positions and cell alternated until the energy does not change */
                    double uprev = u0;
                    for (int icy=1; icy<=opt->ncycle; icy++) {
                        lbfgs_run(&data, 0);
                        lbfgs_run(&data, 1);
                        double u = thermo->u_tot;
                        if (ionode) printf("cycle %3d : U = %.12f  V = %.8f  P = %.3e\n",
                                           icy, u, simuCell->Omega, p_conf(field, thermo));
                        if (fabs(u - uprev) <= 1e-10*fabs(u)) break;
                        uprev = u;
                    }
                }
                iter = opt->istep;
                break;
            case 1: /* SASTRY */
                iter = sastry(&data, &neng);
                break;
        }
        /* final energy and forces */
        double u = energy(&data);
        if (ionode) {
            printf("final energy & pressure (GPa) = %f %f\n", u, p_conf(field, thermo));
            printf(" U = %f  ϕ = %lf  P = %lf  V = %lf  iter = %d\n",u,phigrad(simu->nion,ions),p_conf(field, thermo),simuCell->Omega,iter);
        }
        write_config(ionode, "ISCFF", "a", simu, simuCell, types, ions, simu->ftrajff, iter, ISCFF, simu->coordff);
        if (ionode) {
            if (opt->ioptimizer==0) neng=iter;
            fprintf(fth,"%8zu%20.12f%20.12f%20.12f%8d%8d%20.12f%20.12f\n",
                    ic+1,u,phigrad(simu->nion,ions),p_conf(field, thermo),iter,neng,u0,p0);
        }
    }
    if (ionode) fclose(fth);
    free(data.r0);
    fclosep(ionode,fp);
    mesure_time(simu->timers,OPTIMISATION);
}
