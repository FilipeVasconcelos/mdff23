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
void prop_velocity_verlet(bool ionode, Global* simu,Cell* simuCell,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    //printf("debug inside prop_velocity_verlet\n");
//    statime(23);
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
//    statime(24);
//    mestime(&velocityverletCPUtime,24,23);
// ------------------
    //printf("debug before forces");
    engforce(ionode, simu, simuCell, ions, field, thermo);
    //printf("debug after forces");
// ------------------
//    statime(23);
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
    //statime(24);
    //mestime(&velocityverletCPUtime,24,23);
}

/******************************************************************************/
void prop_pos_vel_verlet(bool ionode, Global* simu,Cell* simuCell,Ion* ions, FieldInfo* field ,MDInfo* md, ThermoInfo* thermo, double* kin){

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
    engforce(ionode, simu, simuCell, ions, field, thermo);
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
void prop_leap_frog(bool ionode, Global* simu,Cell* simuCell,Ion* ions, FieldInfo* field ,MDInfo* md, ThermoInfo* thermo){

    engforce(ionode,simu, simuCell, ions, field, thermo);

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
void prop_agate(bool ionode, Global* simu,Cell* simuCell,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    //printf("debug inside prop_agate\n");
//    statime(12);
    /* ==========================================================
       leap-frog algorithm set the first leap value for r(t-dt)
       if first steps are equilibrated with a velocity-verlet
      ==========================================================*/
/*    if ( lleapequi && istep >= nequil ) {
        egrator = 0;
        lleapequi = false;
        for(int ia=0;ia<simu->nion;ia++) {
            ions[ia].rxs  = ions[ia].rx - ions[ia].vx * md->dt;
            ions[ia].rys  = ions[ia].ry - ions[ia].vy * md->dt;
            ions[ia].rzs  = ions[ia].rz - ions[ia].vz * md->dt;
        }
        printf("  switch to leap-frog %d\n",egrator);
    }
    */
//    printf("debug: %d %d\n",egrator,step);
    switch (md->egrator) {
        case 0: /* nve-lf */
//            prop_leap_frog();
            break;
        case 1: /* nve-vv */
            prop_velocity_verlet(ionode, simu,simuCell,ions,field,md,thermo);
            break;
        case 2: /* nvt-nhc_n*/
//            nhcn();
            break;
    }

//    statime(13);
//    mestime(&propagatorCPUtime,13,12);
//    printf("debug: %f %f %f\n",ttt[12],ttt[13],propagatorCPUtime);
}


