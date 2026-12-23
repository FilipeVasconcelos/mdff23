#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "config.h"
#include "md.h"
#include "io.h"
#include "kinetic.h"
#include "field.h"
#include "thermo.h"
#include "integration.h"
#include "kspace.h"
#include "cell.h"
#include "constants.h"
#include "nmlj.h"

#ifdef DEBUG
    #define DEBUG_NVT_NHCN
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_NVT_NHCN
#endif

/******************************************************************************/
void prop_velocity_verlet(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    //printf("debug inside prop_velocity_verlet\n");
    double *fxs, *fys, *fzs;
    fxs=malloc(simu->nion*sizeof(*fxs));
    fys=malloc(simu->nion*sizeof(*fys));
    fzs=malloc(simu->nion*sizeof(*fzs));
    double dtsq2 = md->dt * md->dt * 0.5;
    double dt2 = md->dt * 0.5;

    for(int ia=0;ia<simu->nion;ia++){
        fxs[ia]=ions[ia].fx;fys[ia]=ions[ia].fy;fzs[ia]=ions[ia].fz;
        ions[ia].rx += ions[ia].vx * md->dt + (ions[ia].fx * dtsq2 ) * ions[ia].invemassia ;
        ions[ia].ry += ions[ia].vy * md->dt + (ions[ia].fy * dtsq2 ) * ions[ia].invemassia ;
        ions[ia].rz += ions[ia].vz * md->dt + (ions[ia].fz * dtsq2 ) * ions[ia].invemassia ;
    }
// ------------------
    engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
// ------------------
    double kin=0.0;
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx += ( fxs[ia] + ions[ia].fx ) * dt2 * ions[ia].invemassia;
        ions[ia].vy += ( fys[ia] + ions[ia].fy ) * dt2 * ions[ia].invemassia;
        ions[ia].vz += ( fzs[ia] + ions[ia].fz ) * dt2 * ions[ia].invemassia;
        kin     += (ions[ia].vx* ions[ia].vx+ ions[ia].vy*ions[ia].vy + ions[ia].vz*ions[ia].vz )*ions[ia].massia;
    }
    // -------------------------
    // full t+dt kinetic energy
    // -------------------------
    thermo->e_kin=kin*0.5;
    free(fxs);
    free(fys);
    free(fzs);
}

/******************************************************************************/
void prop_pos_vel_verlet(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, FieldInfo* field ,MDInfo* md, ThermoInfo* thermo, double* kin){

    double dt2 = md->dt * 0.5;

    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx += ions[ia].fx * dt2 * ions[ia].invemassia;
        ions[ia].vy += ions[ia].fy * dt2 * ions[ia].invemassia;
        ions[ia].vz += ions[ia].fz * dt2 * ions[ia].invemassia;
        ions[ia].rx += ions[ia].vx * md->dt ;
        ions[ia].ry += ions[ia].vy * md->dt ;
        ions[ia].rz += ions[ia].vz * md->dt ;
    }

    /********************/
    engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
    /********************/
    *kin=0.0;
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx += ions[ia].fx  * dt2 * ions[ia].invemassia;
        ions[ia].vy += ions[ia].fy  * dt2 * ions[ia].invemassia;
        ions[ia].vz += ions[ia].fz  * dt2 * ions[ia].invemassia;
        *kin    += (ions[ia].vx * ions[ia].vx + ions[ia].vy * ions[ia].vy + ions[ia].vz * ions[ia].vz ) * ions[ia].massia;
    }
    *kin*=0.5;
}

/******************************************************************************/
void prop_leap_frog(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, FieldInfo* field ,MDInfo* md, ThermoInfo* thermo){

    engforce(ionode,simu, simuCell, ions, types, field, md, thermo);

    //statime(12);
    double dtsq = md->dt * md->dt ;
    double *urx, *ury, *urz;
    double idt = 0.5 / md->dt ;

    urx=malloc(simu->nion*sizeof(*urx));
    ury=malloc(simu->nion*sizeof(*ury));
    urz=malloc(simu->nion*sizeof(*urz));

    double kin=0.0;
    for (int ia=0; ia < simu->nion ; ia++)    {
        // r(t+dt) = 2 r(t) - r (t-dt) + f(t)/m dt*dt
        urx[ia] = 2.0 * ions[ia].rx - ions[ia].rxs + ions[ia].fx * dtsq * ions[ia].invemassia;
        ury[ia] = 2.0 * ions[ia].ry - ions[ia].rys + ions[ia].fy * dtsq * ions[ia].invemassia;
        urz[ia] = 2.0 * ions[ia].rz - ions[ia].rzs + ions[ia].fz * dtsq * ions[ia].invemassia;

        //v(t) = ( r(t+dt) - r(t) ) / ( 2 dt)
        ions[ia].vx = idt * ( urx[ia] - ions[ia].rxs )  ;
        ions[ia].vy = idt * ( ury[ia] - ions[ia].rys )  ;
        ions[ia].vz = idt * ( urz[ia] - ions[ia].rzs )  ;
        kin += (ions[ia].vx*ions[ia].vx + ions[ia].vy * ions[ia].vy + ions[ia].vz*ions[ia].vz) *ions[ia].massia;
        // updated positions r(t-dt) <= r(t)  and r(t) <= r (t+dt)
        ions[ia].rxs = ions[ia].rx ;
        ions[ia].rys = ions[ia].ry ;
        ions[ia].rzs = ions[ia].rz ;
        ions[ia].rx = urx[ia] ;
        ions[ia].ry = ury[ia] ;
        ions[ia].rz = urz[ia] ;
    }
    // -------------------------
    // full t+dt kinetic energy
    // -------------------------
    kin*=0.5;
    thermo->e_kin=kin;
    free(urx);
    free(ury);
    free(urz);
    //statime(13);
    //mestime(&propagatorCPUtime,13,12);

}

/******************************************************************************/
void nhcn(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    double L = 3.0 * (double) simu->nion ;
    double *Q;
    double kini;

    Q=malloc(md->nhc_n*sizeof(*Q));
    for(int i=0;i<md->nhc_n;i++){
        Q[i]= md->timesca_thermo*md->timesca_thermo* md->temp;
    }
    Q[0]=Q[0]*L;

    kini=calc_kin(simu->nion,ions);
    chain_nhcn ( ionode, simu, ions, md, &kini , md->vxi , md->xi , Q , L );
    prop_pos_vel_verlet(ionode, simu, simuCell, ions, types, field, md, thermo, &kini);
    chain_nhcn ( ionode, simu, ions, md, &kini , md->vxi , md->xi , Q , L );
    thermo->e_kin=calc_kin(simu->nion,ions);
    //e_kin=kini*0.5;

    // ===========================================
    //  conserved quantity energy in NVT ensemble
    // ===========================================
    // note on units :
    // [ vxi ] = [ eV ] [ T ]
    // [ Q ]   = [ eV ] [ T ]**2
    // vxi * vxi / Q =  [ eV ]
    // [ temp ] * [xi] = [ eV ]  ( [xi] = sans unité )
    double nvt1,nvt2,nvt3,nvt4;
    nvt1 = L * md->temp * md->xi[0];
    nvt2 = md->vxi[0] * md->vxi[0] * 0.5 / Q[0];
    nvt3 = 0.0;
    nvt4 = 0.0;
    for (int inhc = 1;inhc<md->nhc_n;inhc++){
	nvt3 += md->vxi[inhc] * md->vxi[inhc] * 0.5 / Q[inhc];
        nvt4 += md->temp * md->xi[inhc];
    }
    thermo->e_nvt = nvt1 + nvt2 + nvt3 + nvt4;
#ifdef DEBUG_NVT_NHCN
    io_pnode printf("  e_nvt"ff5"\n",thermo->e_nvt,nvt1,nvt2,nvt3,nvt4);
#endif

    free(Q);
}

/******************************************************************************/
// [1] Molecular Physics, (1996), v87, n5, p1117 Martyna and al.
// [2] Phys Lett. A, (1190), v150 n5,6,7, p262, Yoshida
// [3] https://files.nyu.edu/mt33/public/abstracts/a6_19_s18.pdf
/******************************************************************************/
void chain_nhcn ( bool ionode, Global* simu, Ion* ions, MDInfo* md, double *kin , double* vxi , double* xi , double* Q , double L ){

    //printf("in chain_nhcn\n");
    double *yosh_w, *dt_yosh, *G;
    yosh_w = malloc(md->nhc_yosh_order *sizeof(*yosh_w));
    dt_yosh = malloc(md->nhc_yosh_order *sizeof(*dt_yosh));
    G = malloc(md->nhc_n*sizeof(*G));
    for (int i=0;i<md->nhc_n;i++){
        G[i]=0.0;
    }
    for (int i=0;i<md->nhc_yosh_order;i++){
        yosh_w[i]=0.0;
        dt_yosh[i]=0.0;
    }
    //printf("here!!!\n");

    switch ( md->nhc_yosh_order ) {
        default :
            io_node pError("value of yoshida order not available\n");
            exit(-1);
            break;
        case 1:
            yosh_w[0]=1.0;
            break;
        case 3:
            yosh_w[0] = 1.0/(2.0-pow(2.0,1.0/3.0));
            yosh_w[1] = 1.0 - 2.0 * yosh_w[0] ;
            yosh_w[2] = yosh_w[0];
            break;
        case 5:
            yosh_w[0] = 1.0/(4.0-pow(4,1.0/3.0));
            yosh_w[1] = yosh_w[0];
            yosh_w[2] = yosh_w[0];
            yosh_w[3] = yosh_w[0];
            yosh_w[4] = 1.0 - 4.0 * yosh_w[0];
            break;
        case 7:
            yosh_w[0]=  .78451361047756;
            yosh_w[1]=  .235573213359357;
            yosh_w[2]=-1.17767998417887;
            yosh_w[3]= 1.0-2.0*(yosh_w[0]+yosh_w[1]+yosh_w[2]);
            yosh_w[4]=yosh_w[2];
            yosh_w[5]=yosh_w[1];
            yosh_w[6]=yosh_w[0];
            break;
        case 9:
            break;
    }
    for (int i=0;i<md->nhc_yosh_order;i++){
        dt_yosh[i]=yosh_w[i]*md->dt/((double) md->nhc_mults);
    }
    double s=1.0;
    G[0] =  2.0 * (*kin) - L * md->temp;

    double dts,dts2,dts4,dts8;

    for (int k=0;k<md->nhc_mults;k++){
        for (int j=0;j<md->nhc_yosh_order;j++){
            dts  = dt_yosh[j];
            dts2 = dts  * 0.5;
            dts4 = dts2 * 0.5;
            dts8 = dts4 * 0.5;
            /* nhc_n = 1 : G[0] is the force from the particles (no vxi[-1]) */
            if (md->nhc_n > 1) G[md->nhc_n-1] = ( vxi[md->nhc_n-2] * vxi[md->nhc_n-2] / Q[md->nhc_n-2] - md->temp);
            vxi[md->nhc_n-1] += G[md->nhc_n-1] * dts4;
            for (int inh=md->nhc_n-2;inh>-1;inh--){
                if (inh>0) G[inh] = ( vxi[inh-1] * vxi[inh-1] / Q[inh-1] - md->temp);
                //scale thermo momentum
                vxi[inh] *= exp (-vxi[inh+1] * dts8 / Q [inh+1] );
                //propagate thermo momentum
                vxi[inh] += G[inh]*dts4;
                //scale thermo momentum
                vxi[inh] *= exp ( -vxi [inh+1] * dts8 / Q [inh+1] );
            }
            //exp5: scale velocities
            s *= exp ( - vxi[0] * dts2 / Q [0] );
            //exp6 : propagating xi
            //minus in [3] seems to be wrong ????
            for(int i=0;i<md->nhc_n;i++){
                xi[i] += vxi[i] * dts2 / Q[i];
            }
            G[0] = 2.0*(*kin)*s*s - L * md->temp;
            for (int inh=0;inh<md->nhc_n-1;inh++){
                //scale thermo momentum
                vxi[inh] *= exp(-vxi[inh+1] * dts8 / Q [inh+1] );
                //propagate thermo momentum
                vxi[inh] += G[inh]*dts4;
                //scale thermo momentum
                vxi[inh] *= exp ( -vxi [inh+1] * dts8 / Q [inh+1] );
                G[inh+1] = ( vxi [inh] * vxi[inh] / Q[inh] - md->temp);
            }
            vxi[md->nhc_n-1] += G[md->nhc_n-1] * dts4;
        }
    }
    *kin=0.0;
    for(int ia=0; ia<simu->nion; ia++) {
        ions[ia].vx *= s;
        ions[ia].vy *= s;
        ions[ia].vz *= s;
        *kin    += ( ions[ia].vx*ions[ia].vx +ions[ia].vy*ions[ia].vy + ions[ia].vz*ions[ia].vz ) * ions[ia].massia;
    }

    *kin*=0.5;
    free(G);
    free(yosh_w);
    free(dt_yosh);

}

/******************************************************************************/
/* Nose-Hoover thermostat (one thermostat, no chain)                         */
/* same algorithm as nose_hoover in mdff (Fortran) integration.f90            */
/******************************************************************************/
static void nh_half_step(Global* simu, Ion* ions, MDInfo* md, double kin, double Q, double L, double dt2, double dt4){
    md->vxi[0] += ( 2.0*kin - L * md->temp ) * dt4 / Q;
    double s = exp ( - md->vxi[0] * dt2 );
    for (int ia=0;ia<simu->nion;ia++){
        ions[ia].vx *= s;
        ions[ia].vy *= s;
        ions[ia].vz *= s;
    }
    md->vxi[0] += ( 2.0*kin*s*s - L * md->temp ) * dt4 / Q;
    md->xi[0]  += md->vxi[0] * dt2;
}

void nh(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    double dt2 = md->dt * 0.5;
    double dt4 = dt2 * 0.5;
    double L   = 3.0 * (double) simu->nion ;
    double Q   = md->timesca_thermo * md->timesca_thermo * md->temp * L;
    double kin;

    kin=calc_kin(simu->nion,ions);
    nh_half_step(simu, ions, md, kin, Q, L, dt2, dt4);
    prop_pos_vel_verlet(ionode, simu, simuCell, ions, types, field, md, thermo, &kin);
    nh_half_step(simu, ions, md, kin, Q, L, dt2, dt4);
    thermo->e_kin=calc_kin(simu->nion,ions);

    // conserved quantity energy in NVT ensemble
    thermo->e_nvt = L * md->temp * md->xi[0] + md->vxi[0] * md->vxi[0] * 0.5 * Q;
}


/******************************************************************************/
/*            NPT : isotropic cell, Nose-Hoover chains (npt-nhcnp)            */
/* Martyna, Tuckerman, Tobias, Klein, Mol. Phys. 87, 1117 (1996)              */
/* same scheme as nose_hoover_chain_n_p in mdff (Fortran) integration.f90     */
/******************************************************************************/

/* one Yoshida sub-step (dts) of a Nose-Hoover chain of length n coupled to   */
/* Nf degrees of freedom with kinetic energy twoK/2. returns the scaling of   */
/* the coupled velocities.                                                    */
static double nhc_substep(int n, double* v, double* x, double* Q, double temp,
                          double twoK, double Nf, double dts){
    double dts2 = dts  * 0.5;
    double dts4 = dts2 * 0.5;
    double dts8 = dts4 * 0.5;
    double G;
    /* descending pass */
    G = (n>1) ? v[n-2]*v[n-2]/Q[n-2] - temp : twoK - Nf*temp;
    v[n-1] += G * dts4;
    for (int i=n-2;i>=0;i--){
        G = (i>0) ? v[i-1]*v[i-1]/Q[i-1] - temp : twoK - Nf*temp;
        v[i] *= exp ( - v[i+1] * dts8 / Q[i+1] );
        v[i] += G * dts4;
        v[i] *= exp ( - v[i+1] * dts8 / Q[i+1] );
    }
    double s = exp ( - v[0] * dts2 / Q[0] );
    for (int i=0;i<n;i++) x[i] += v[i] * dts2 / Q[i];
    twoK *= s*s;
    /* ascending pass */
    for (int i=0;i<n-1;i++){
        G = (i>0) ? v[i-1]*v[i-1]/Q[i-1] - temp : twoK - Nf*temp;
        v[i] *= exp ( - v[i+1] * dts8 / Q[i+1] );
        v[i] += G * dts4;
        v[i] *= exp ( - v[i+1] * dts8 / Q[i+1] );
    }
    G = (n>1) ? v[n-2]*v[n-2]/Q[n-2] - temp : twoK - Nf*temp;
    v[n-1] += G * dts4;
    return s;
}

/* virial pressure (eV/A^3) driving the barostat, LJ tail included */
static double pvirial_tot(Cell* simuCell, FieldInfo* field, ThermoInfo* thermo){
    double pvir = ( thermo->pvir_lj + thermo->pvir_bmhftd + thermo->pvir_morse + thermo->pvir_coul ) * PRESS_UNIT;
    if (field->lnmlj) pvir += field->nmlj->pvtail;
    return pvir;
}

/* G_e = (1 + 3/L) 2K + 3 V ( P_vir - P_ext ) */
static double force_baro(double kin, double pvir, double Omega, MDInfo* md, double L){
    return ( 1.0 + 3.0 / L ) * 2.0 * kin + 3.0 * Omega * ( pvir - md->press );
}

/* order 1 : barostat kick then thermostats ; order 2 : thermostats then kick */
static void chain_nhcnp(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo,
                        MDInfo* md, double* kin, double* Q, double* Qb, double W, double L, int order){
    double yosh_w[7];
    double dt2 = md->dt * 0.5;
    switch ( md->nhc_yosh_order ) {
        case 1: yosh_w[0]=1.0; break;
        case 3:
            yosh_w[0] = 1.0/(2.0-pow(2.0,1.0/3.0));
            yosh_w[1] = 1.0 - 2.0 * yosh_w[0];
            yosh_w[2] = yosh_w[0];
            break;
        case 5:
            yosh_w[0] = 1.0/(4.0-pow(4.0,1.0/3.0));
            yosh_w[1] = yosh_w[0]; yosh_w[2] = yosh_w[0]; yosh_w[3] = yosh_w[0];
            yosh_w[4] = 1.0 - 4.0 * yosh_w[0];
            break;
        case 7:
            yosh_w[0]=  .78451361047756;
            yosh_w[1]=  .235573213359357;
            yosh_w[2]=-1.17767998417887;
            yosh_w[3]= 1.0-2.0*(yosh_w[0]+yosh_w[1]+yosh_w[2]);
            yosh_w[4]=yosh_w[2]; yosh_w[5]=yosh_w[1]; yosh_w[6]=yosh_w[0];
            break;
        default :
            fprintf(stderr,"ERROR : value of yoshida order not available\n");
            exit(-1);
    }
    if (order == 1) md->ve += force_baro(*kin, pvirial_tot(simuCell,field,thermo), simuCell->Omega, md, L) * dt2;

    double s = 1.0;
    for (int k=0;k<md->nhc_mults;k++){
        for (int j=0;j<md->nhc_yosh_order;j++){
            double dts = yosh_w[j] * md->dt / ((double) md->nhc_mults);
            /* thermostat of the barostat (one degree of freedom) */
            md->ve *= nhc_substep(md->nhc_n, md->vxib, md->xib, Qb, md->temp, md->ve*md->ve/W, 1.0, dts);
            /* thermostat of the particles */
            double sj = nhc_substep(md->nhc_n, md->vxi, md->xi, Q, md->temp, 2.0*(*kin)*s*s, L, dts);
            s *= sj;
        }
    }
    for(int ia=0; ia<simu->nion; ia++) {
        ions[ia].vx *= s;
        ions[ia].vy *= s;
        ions[ia].vz *= s;
    }
    *kin = calc_kin(simu->nion,ions);

    if (order == 2) md->ve += force_baro(*kin, pvirial_tot(simuCell,field,thermo), simuCell->Omega, md, L) * dt2;
}

/* sinh(x)/x */
static double sinhx_x(double x){
    double x2 = x*x;
    double e2 = 1.0/6.0, e4 = e2/20.0, e6 = e4/42.0, e8 = e6/72.0, e10 = e8/110.0;
    return ( ( ( (e10*x2+e8)*x2+e6)*x2 + e4) *x2 + e2 ) * x2 + 1.0;
}

static void prop_pos_vel_verlet_npt(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types,
                                    FieldInfo* field ,MDInfo* md, ThermoInfo* thermo, double* kin, double L, double W){
    double dt2 = md->dt * 0.5;
    double dt4 = dt2 * 0.5;
    double alpha = 1.0 + 3.0 / L;
    double arg, aa, bb;

    /* v(t+dt/2) */
    arg = alpha * md->ve * dt4 / W;
    aa  = exp ( - arg );
    bb  = aa * dt2 * sinhx_x(arg);
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx = ions[ia].vx * aa * aa + ions[ia].fx * bb * ions[ia].invemassia;
        ions[ia].vy = ions[ia].vy * aa * aa + ions[ia].fy * bb * ions[ia].invemassia;
        ions[ia].vz = ions[ia].vz * aa * aa + ions[ia].fz * bb * ions[ia].invemassia;
    }

    /* volume : xe = log(V/V0)/3 */
    double dxe = md->ve * md->dt / W;
    double Omega_old = simuCell->Omega;
    md->xe += dxe;
    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            simuCell->A[i][j] *= exp(dxe);
        }
    }
    lattice(simuCell);
    simu->rhoN = (double) simu->nion * simuCell->inveOmega;
    /* Ewald k vectors follow the cell : k -> k (V_old/V)^(1/3) */
    if (field->lcoulombic) scale_kmesh(field->ewald->km, field->ewald->alphaES, cbrt(Omega_old/simuCell->Omega));
    /* long range correction of LJ : u ~ 1/V , p ~ 1/V^2 */
    if (field->lnmlj) {
        double f = Omega_old / simuCell->Omega;
        field->nmlj->utail  *= f;
        field->nmlj->ptail  *= f*f;
        field->nmlj->pvtail *= f*f;
    }

    /* r(t+dt) */
    arg = md->ve * dt2 / W;
    aa  = exp ( arg );
    bb  = aa * md->dt * sinhx_x(arg);
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].rx = ions[ia].rx * aa * aa + ions[ia].vx * bb;
        ions[ia].ry = ions[ia].ry * aa * aa + ions[ia].vy * bb;
        ions[ia].rz = ions[ia].rz * aa * aa + ions[ia].vz * bb;
    }

    /********************/
    engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
    /********************/

    /* v(t+dt) */
    arg = alpha * md->ve * dt4 / W;
    aa  = exp ( - arg );
    bb  = aa * dt2 * sinhx_x(arg);
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx = ions[ia].vx * aa * aa + ions[ia].fx * bb * ions[ia].invemassia;
        ions[ia].vy = ions[ia].vy * aa * aa + ions[ia].fy * bb * ions[ia].invemassia;
        ions[ia].vz = ions[ia].vz * aa * aa + ions[ia].fz * bb * ions[ia].invemassia;
    }
    *kin = calc_kin(simu->nion,ions);
}

static void nhcnp(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    int n = md->nhc_n;
    double L = 3.0 * (double) simu->nion ;
    double *Q  = malloc(n*sizeof(*Q));
    double *Qb = malloc(n*sizeof(*Qb));
    for(int i=0;i<n;i++){
        Q[i]  = md->timesca_thermo * md->timesca_thermo * md->temp;
        Qb[i] = md->timesca_baro   * md->timesca_baro   * md->temp;
    }
    Q[0] *= L;
    double W = ( L + 3.0 ) * md->timesca_baro * md->timesca_baro * md->temp;

    double kin = calc_kin(simu->nion,ions);
    chain_nhcnp(simu, simuCell, ions, field, thermo, md, &kin, Q, Qb, W, L, 1);
    prop_pos_vel_verlet_npt(ionode, simu, simuCell, ions, types, field, md, thermo, &kin, L, W);
    chain_nhcnp(simu, simuCell, ions, field, thermo, md, &kin, Q, Qb, W, L, 2);
    thermo->e_kin = kin;

    /* conserved quantity of the NPT ensemble (added to Htot)                 */
    /* P V + ve^2/2W + L kT xi_1 + kT sum_{i>1} xi_i + kT sum xib_i           */
    /*     + sum vxi^2/2Q + sum vxib^2/2Qb                                    */
    double e_npt = md->press * simuCell->Omega + md->ve * md->ve * 0.5 / W ;
    e_npt += L * md->temp * md->xi[0];
    for (int i=0;i<n;i++){
        if (i>0) e_npt += md->temp * md->xi[i];
        e_npt += md->temp * md->xib[i];
        e_npt += md->vxi[i]  * md->vxi[i]  * 0.5 / Q[i];
        e_npt += md->vxib[i] * md->vxib[i] * 0.5 / Qb[i];
    }
    /* LJ tail : the barostat is driven by the virial tail pvtail ~ 1/V^2,      */
    /* whose potential is pvtail * V (not utail, which differs by the u(rc)     */
    /* term) : replace utail (already in the energy) by pvtail * V              */
    if (field->lnmlj) e_npt += field->nmlj->pvtail * simuCell->Omega - field->nmlj->utail;
    thermo->e_nvt = e_npt;
    free(Q);
    free(Qb);
}

/******************************************************************************/
/*            NVE : Beeman integrator (nve-be), as beeman in mdff             */
/* r(t+dt) = r + v dt + ( 2/3 f(t) - 1/6 f(t-dt) ) dt^2 / m                   */
/* v(t+dt) = v + ( 1/3 f(t+dt) + 5/6 f(t) - 1/6 f(t-dt) ) dt / m              */
/* f(t-dt) is kept in ions[].fxs (set to f(0) at the start of run_md)         */
/******************************************************************************/
static void beeman(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types,
                   FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    const double onesix   = 1.0 / 6.0;
    const double onethree = 2.0 * onesix;
    const double twothree = 4.0 * onesix;
    const double fivesix  = 5.0 * onesix;
    double dtsq = md->dt * md->dt;
    double *fxt, *fyt, *fzt;
    fxt=malloc(simu->nion*sizeof(*fxt));
    fyt=malloc(simu->nion*sizeof(*fyt));
    fzt=malloc(simu->nion*sizeof(*fzt));

    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].rx += ions[ia].vx * md->dt + ( twothree * ions[ia].fx - onesix * ions[ia].fxs ) * dtsq * ions[ia].invemassia;
        ions[ia].ry += ions[ia].vy * md->dt + ( twothree * ions[ia].fy - onesix * ions[ia].fys ) * dtsq * ions[ia].invemassia;
        ions[ia].rz += ions[ia].vz * md->dt + ( twothree * ions[ia].fz - onesix * ions[ia].fzs ) * dtsq * ions[ia].invemassia;
        fxt[ia]=ions[ia].fx; fyt[ia]=ions[ia].fy; fzt[ia]=ions[ia].fz;
    }
    /********************/
    engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
    /********************/
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].vx += ( onethree * ions[ia].fx + fivesix * fxt[ia] - onesix * ions[ia].fxs ) * md->dt * ions[ia].invemassia;
        ions[ia].vy += ( onethree * ions[ia].fy + fivesix * fyt[ia] - onesix * ions[ia].fys ) * md->dt * ions[ia].invemassia;
        ions[ia].vz += ( onethree * ions[ia].fz + fivesix * fzt[ia] - onesix * ions[ia].fzs ) * md->dt * ions[ia].invemassia;
        ions[ia].fxs = fxt[ia]; ions[ia].fys = fyt[ia]; ions[ia].fzs = fzt[ia];
    }
    thermo->e_kin=calc_kin(simu->nion,ions);
    free(fxt);
    free(fyt);
    free(fzt);
}

/******************************************************************************/
/*  NVT : Nose-Hoover chain of two thermostats (nvt-nhc2), as nose_hoover_chain2
    in mdff : Frenkel and Smit (Understanding Molecular Simulation, case study 25,
    algorithm 31). vxi are the thermostat velocities.                         */
/******************************************************************************/
static void chain_nhc2(Global* simu, Ion* ions, MDInfo* md, double kin, double* Q, double L){

    double dt2 = md->dt * 0.5;
    double dt4 = dt2 * 0.5;
    double dt8 = dt4 * 0.5;
    double *vxi = md->vxi;
    double G1, G2, s;

    G2      = ( Q[0] * vxi[0] * vxi[0] - md->temp ) / Q[1];
    vxi[1] += G2 * dt4;
    vxi[0] *= exp ( - vxi[1] * dt8 );
    G1      = ( 2.0 * kin - L * md->temp ) / Q[0];
    vxi[0] += G1 * dt4;
    vxi[0] *= exp ( - vxi[1] * dt8 );
    s       = exp ( - vxi[0] * dt2 );
    md->xi[0] += vxi[0] * dt2;
    md->xi[1] += vxi[1] * dt2;
    vxi[0] *= exp ( - vxi[1] * dt8 );
    G1      = ( 2.0 * kin * s * s - L * md->temp ) / Q[0];
    vxi[0] += G1 * dt4;
    vxi[0] *= exp ( - vxi[1] * dt8 );
    G2      = ( Q[0] * vxi[0] * vxi[0] - md->temp ) / Q[1];
    vxi[1] += G2 * dt4;

    for (int ia=0;ia<simu->nion;ia++){
        ions[ia].vx *= s;
        ions[ia].vy *= s;
        ions[ia].vz *= s;
    }
}

static void nhc2(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    double L = 3.0 * (double) simu->nion ;
    double Q[2];
    Q[0] = md->timesca_thermo * md->timesca_thermo * md->temp * L;
    Q[1] = md->timesca_thermo * md->timesca_thermo * md->temp;
    double kin;

    kin=calc_kin(simu->nion,ions);
    chain_nhc2(simu, ions, md, kin, Q, L);
    prop_pos_vel_verlet(ionode, simu, simuCell, ions, types, field, md, thermo, &kin);
    chain_nhc2(simu, ions, md, kin, Q, L);
    thermo->e_kin=calc_kin(simu->nion,ions);

    /* conserved quantity : thermostat velocities vxi => kinetic term Q vxi^2 / 2 */
    thermo->e_nvt = L * md->temp * md->xi[0] + md->temp * md->xi[1]
                  + 0.5 * Q[0] * md->vxi[0] * md->vxi[0]
                  + 0.5 * Q[1] * md->vxi[1] * md->vxi[1];
}

/******************************************************************************/
/*  NPE equilibration (npe-vv) : Berendsen-like volume rescaling, as
    rescale_volume in mdff. lambda = 1 - dt/tauP (P0 - P) is the volume ratio
    (pressures in eV/A^3), lengths are scaled by lambda^(1/3).               */
/******************************************************************************/
void rescale_volume(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    /* current pressure (GPa) : virial + LJ tail + kinetic, as info_thermo */
    double ptail = (field->lnmlj) ? field->nmlj->ptail : 0.0;
    double ekin  = calc_kin(simu->nion, ions);
    double T     = calc_temp(simu->nion, ekin);
    double P     = ( thermo->pvir_lj + thermo->pvir_bmhftd + thermo->pvir_morse + thermo->pvir_coul + ptail )
                 + (double) simu->nion * T * BOLTZ_UNIT * simuCell->inveOmegaPU;
    P *= PRESS_UNIT; /* eV/A^3 */

    double lambda  = 1.0 - ( md->dt / md->tauPberendsen ) * ( md->press - P );
    double lambda3 = cbrt(lambda);
    double Omega_old = simuCell->Omega;

    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            simuCell->A[i][j] *= lambda3;
        }
    }
    lattice(simuCell);
    simu->rhoN = (double) simu->nion * simuCell->inveOmega;
    for(int ia=0;ia<simu->nion;ia++){
        ions[ia].rx *= lambda3;
        ions[ia].ry *= lambda3;
        ions[ia].rz *= lambda3;
    }
    /* Ewald k vectors and LJ tail follow the cell (as in npt-nhcnp) */
    if (field->lcoulombic) scale_kmesh(field->ewald->km, field->ewald->alphaES, cbrt(Omega_old/simuCell->Omega));
    if (field->lnmlj) {
        double f = Omega_old / simuCell->Omega;
        field->nmlj->utail  *= f;
        field->nmlj->ptail  *= f*f;
        field->nmlj->pvtail *= f*f;
    }
    if (ionode && iopnode(md->istep, md->npas, md->nprint)) {
        putchar('\n');
        printf("  Berendsen barostat\n");
        printf("  current pressure      P  = %10.4f (GPa)\n", P/PRESS_UNIT);
        printf("  wanted  pressure      P0 = %10.4f (GPa)\n", md->press/PRESS_UNIT);
        printf("  volume rescaled by       = %12.8f\n", lambda);
    }
}

/******************************************************************************/
void prop_agate(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, 
                FieldInfo* field, MDInfo* md, ThermoInfo* thermo)
{
    
    start_timer(simu->timers,PROP_AGATE);
    switch (md->egrator) {
        case 0: /* nve-lf */
            prop_leap_frog(ionode, simu,simuCell,ions,types, field,md,thermo);
            break;
        case 5: /* nve-be */
            beeman(ionode, simu,simuCell,ions,types, field,md,thermo);
            break;
        case 7: /* nvt-and : velocity verlet, collisions in run_md */
        case 9: /* npe-vv  : velocity verlet, volume rescaling in run_md */
            prop_velocity_verlet(ionode, simu,simuCell,ions,types, field,md,thermo);
            break;
        case 8: /* nvt-nhc2 */
            nhc2(ionode, simu, simuCell, ions, types, field, md, thermo);
            break;
        case 1: /* nve-vv */
            prop_velocity_verlet(ionode, simu,simuCell,ions,types, field,md,thermo);
            break;
        case 2: /* nvt-nhc_n*/
            nhcn(ionode, simu, simuCell, ions, types, field, md, thermo);
            break;
        case 3: /* nvt-nh */
            nh(ionode, simu, simuCell, ions, types, field, md, thermo);
            break;
        case 4: /* npt-nhcnp */
            nhcnp(ionode, simu, simuCell, ions, types, field, md, thermo);
            break;
    }
    mesure_time(simu->timers,PROP_AGATE);
}


