#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "md.h"
#include "mathff.h"
/******************************************************************************/
void maxwellboltzmann_velocities(Global* simu, MDInfo* md, Ion* ions)
{
    double rtemp;
    double sx=0.0; double sy=0.0; double sz=0.0;

    for ( int ia=0; ia < simu->nion; ia++ ) {
        rtemp = sqrt(md->temp*ions[ia].invemassia);
        ions[ia].vx = rtemp * box_muller(0.0,1.0);
        ions[ia].vy = rtemp * box_muller(0.0,1.0);
        ions[ia].vz = rtemp * box_muller(0.0,1.0);
        sx += ions[ia].vx;
        sy += ions[ia].vy;
        sz += ions[ia].vz;
    }
    sx*=simu->invnion;
    sy*=simu->invnion;
    sz*=simu->invnion;
    for ( int ia=0; ia < simu->nion; ia++ ) {
        ions[ia].vx += -sx;
        ions[ia].vy += -sy;
        ions[ia].vz += -sz;
    }
}

/******************************************************************************/
double calc_kin(size_t nion, Ion* ions) {
    double kin = 0.0;
    for (int ia=0; ia< nion; ia++) {
        kin += ( ions[ia].vx*ions[ia].vx + ions[ia].vy*ions[ia].vy + ions[ia].vz*ions[ia].vz ) * ions[ia].massia ;
    }
    kin*=0.5;
    return kin;
}

/******************************************************************************/
double calc_temp(size_t nion, double kin) {
    return ( 2.0 * kin ) / ( 3.0 * ((double) nion)  * BOLTZ_UNIT );
}

/******************************************************************************/
void rescale_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md,Ion* ions){
    double sx=0.0; double sy=0.0; double sz=0.0;
    double ekin = calc_kin(simu->nion, ions);
    double T    = calc_temp(simu->nion,ekin);
    double lambda;
    if (md->egrator !=2 ) {
        lambda = sqrt(1.0 + (md->dt / md->tauTberendsen) * (( md->temp / T / BOLTZ_UNIT ) - 1.0 )) ;
    }
    else {
        lambda = sqrt(1.0 + (( md->temp / T / BOLTZ_UNIT ) - 1.0 )) ;
    }
    for(int ia=0; ia< simu->nion; ia++) {
        ions[ia].vx *= lambda;
        ions[ia].vy *= lambda;
        ions[ia].vz *= lambda;
        sx += ions[ia].vx ;
        sy += ions[ia].vy ;
        sz += ions[ia].vz ;
    }
    sx*=simu->invnion;
    sy*=simu->invnion;
    sz*=simu->invnion;
    for(int ia=0; ia< simu->nion; ia++) {
        ions[ia].vx -= sx;
        ions[ia].vy -= sy;
        ions[ia].vz -= sz;
    }
    if ( (ionode) && ( verbose) ) {
        SEPARATOR;
        printf("initial kinetic energy info\n");
        LSEPARATOR;
        printf("effective temperature T  = %10.4f\n",T);
        printf("wanted temperature    T0 = %10.4f\n",md->temp/BOLTZ_UNIT);
        if (md->egrator !=2 ) {
            printf("velocities rescaled by   : "FORMAT_ee(2)"\n",lambda,(md->dt/md->tauTberendsen)*((md->temp/T/BOLTZ_UNIT)-1.0));
        }
        else {
            printf("velocities rescaled by   : "FORMAT_ee(2)"\n",lambda,(md->temp/T/BOLTZ_UNIT)-1.0);
        }
    }
    //ekin = calc_kin(nion, ions);
    //T    = calc_temp(nion,ekin);
    //sample_config(0);
//    printf("debug\n");
//    printf("debug : %d %d %d\n",ionode,istep,nprint);
//    printf("debug : %d \n",ionode && istep%nprint==0 && !istep);
    if (ionode && md->istep%md->nprint==0 && ! md->istep) {
        printf("  rescaling  :  %f \n",lambda);
    }
}

/******************************************************************************/
void print_velocities(bool ionode, size_t nion,Ion* ions)
{
    if (ionode){
        for ( size_t ia=0; ia < nion; ia++)
        {
            printf(FORMAT_IONF,ions[ia].atypia,ia,ions[ia].vx,ions[ia].vy,ions[ia].vz);
        }
    }
}

/******************************************************************************/
void init_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md, Ion* ions)
{
    maxwellboltzmann_velocities(simu,md,ions);
    rescale_velocities(ionode,verbose,simu,md,ions);
    //print_velocities(ionode,simu->nion,ions);
}

