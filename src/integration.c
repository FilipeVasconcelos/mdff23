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
void prop_agate(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, 
                FieldInfo* field, MDInfo* md, ThermoInfo* thermo)
{
    
    start_timer(simu->timers,PROP_AGATE);
    switch (md->egrator) {
        case 0: /* nve-lf */
//            prop_leap_frog();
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
    }
    mesure_time(simu->timers,PROP_AGATE);
}


