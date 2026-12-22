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
#include "kinetic.h"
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
void rescale_velocities(bool ionode, bool inside_mdloop, Global* simu, MDInfo* md, Ion* ions, ThermoInfo* thermo){
    double ekin = calc_kin(simu->nion, ions);
    double T    = calc_temp(simu->nion,ekin);
    double lambda;
    if (md->egrator !=2 ) {
        lambda = sqrt(1.0 + (md->dt / md->tauTberendsen) * (( md->temp / T / BOLTZ_UNIT ) - 1.0 )) ;
    }
    else {
        lambda = sqrt(1.0 + (( md->temp / T / BOLTZ_UNIT ) - 1.0 )) ;
    }

    /* stochastic velocity rescaling (CSVR, Bussi, Donadio, Parrinello 2007)
       only inside the MD loop : the initial velocities are simply rescaled
       to the target temperature and the conserved quantity starts at 0     */
    int ndeg;
    double sigma, taut, kin_new;
    bool csvr = md->lcsvr && inside_mdloop;
    if (csvr) {
        ndeg                 = 3 * simu->nion - 3;
        sigma                = ndeg * md->temp * 0.5;
        /* csvr_kinetic_energy expects the relaxation time in units of
           "how often it is called" i.e. dt * nequilT                       */
        taut                 = md->taucsvr / ( md->dt * (double) md->nequilT );
        kin_new              = csvr_kinetic_energy(ekin,sigma,ndeg,taut);
        thermo->csvr_conint -= (kin_new-ekin);
        lambda               = sqrt(kin_new/ekin);
    }
    /* quench : constant factor (as in mdff) */
    if (md->annealing != 1.0) lambda = md->annealing;

    double sx=0.0; double sy=0.0; double sz=0.0;
    for(int ia=0; ia< simu->nion; ia++) {
        ions[ia].vx *= lambda;
        ions[ia].vy *= lambda;
        ions[ia].vz *= lambda;
        sx += ions[ia].vx    ;
        sy += ions[ia].vy    ;
        sz += ions[ia].vz    ;
    }
    sx*=simu->invnion;
    sy*=simu->invnion;
    sz*=simu->invnion;
    for(int ia=0; ia< simu->nion; ia++) {
        ions[ia].vx -= sx;
        ions[ia].vy -= sy;
        ions[ia].vz -= sz;
    }
    if ( (ionode) && (!inside_mdloop) ) {
        printlabel(true,"initial kinetic energy info");
    } 
    if (iopnode(md->istep, md->npas, md->nprint)) {
        putchar('\n');
        printf("  effective temperature T  = %10.4f\n",T);
        printf("  wanted temperature    T0 = %10.4f %10.4f %10.4f \n",md->temp/BOLTZ_UNIT,md->temp,BOLTZ_UNIT);
        if (csvr) {
            printf("  velocities rescaled by (lambda)  : ("FORMAT_ee(1)") (csvr)\n",lambda);
            printf("  csvr conserved contribution      : ("FORMAT_ee(1)")\n",thermo->csvr_conint);
        }
        else if (md->egrator !=2 ) {
            printf("  velocities rescaled by (lambda)  : ("FORMAT_ee(1)")"FORMAT_ee(1)"\n",lambda,(md->dt/md->tauTberendsen)*((md->temp/T/BOLTZ_UNIT)-1.0));
        }
        else {
            printf("  velocities rescaled by (lambda)  : ("FORMAT_ee(1)")"FORMAT_ee(1)"\n",lambda,(md->temp/T/BOLTZ_UNIT)-1.0);
        }
    }
}

/******************************************************************************/
void print_velocities(bool ionode, size_t nion,Ion* ions)
{
    if (ionode){
        for ( size_t ia=0; ia < nion; ia++)
        {
            printf(FORMAT_IONF(3),ions[ia].atypia,ia,ions[ia].vx,ions[ia].vy,ions[ia].vz);
        }
    }
}

/******************************************************************************/
/* setvel Uniform : uniform distribution in [-0.5,0.5[, c.o.m. removed, then
   scaled to the wanted temperature (as uniform_random_velocities in mdff,
   Frenkel and Smit case study 4; here with the masses)                       */
void uniform_velocities(bool ionode, Global* simu, MDInfo* md, Ion* ions)
{
    double sx=0.0; double sy=0.0; double sz=0.0;
    for ( int ia=0; ia < simu->nion; ia++ ) {
        ions[ia].vx = randD() - 0.5;
        ions[ia].vy = randD() - 0.5;
        ions[ia].vz = randD() - 0.5;
        sx += ions[ia].vx;
        sy += ions[ia].vy;
        sz += ions[ia].vz;
    }
    sx*=simu->invnion;
    sy*=simu->invnion;
    sz*=simu->invnion;
    for ( int ia=0; ia < simu->nion; ia++ ) {
        ions[ia].vx -= sx;
        ions[ia].vy -= sy;
        ions[ia].vz -= sz;
    }
    double T = calc_temp(simu->nion, calc_kin(simu->nion, ions));
    double f = sqrt( md->temp / BOLTZ_UNIT / T );
    for ( int ia=0; ia < simu->nion; ia++ ) {
        ions[ia].vx *= f;
        ions[ia].vy *= f;
        ions[ia].vz *= f;
    }
    if (ionode) {
        printf("velocities from uniform distribution (setvel Uniform)\n");
        printf("initial temperature = %.4f K\n", calc_temp(simu->nion, calc_kin(simu->nion, ions)));
    }
}

/* nvt-and : Andersen thermostat. Each ion collides with the heat bath with
   probability nuandersen*dt per step and gets a new Maxwell-Boltzmann velocity
   (as andersen_velocities in mdff; nuandersen in ps^-1)                      */
void andersen_velocities(Global* simu, MDInfo* md, Ion* ions)
{
    double prob = md->nuandersen * md->dt / TIME_UNIT;
    for ( int ia=0; ia < simu->nion; ia++ ) {
        if ( randD() < prob ) {
            double sigma = sqrt(md->temp*ions[ia].invemassia);
            ions[ia].vx = sigma * box_muller(0.0,1.0);
            ions[ia].vy = sigma * box_muller(0.0,1.0);
            ions[ia].vz = sigma * box_muller(0.0,1.0);
        }
    }
}

void init_velocities(bool ionode, bool in_mdloop, Global* simu, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo)
{
    if (md->setvel == 1) {
        uniform_velocities(ionode,simu,md,ions);
    } else {
        maxwellboltzmann_velocities(simu,md,ions);
        rescale_velocities(ionode,in_mdloop,simu,md,ions,thermo);
    }
    sample_config(ionode,simu,ions,types,"just after init_velocities");
}




/******************************************************************************/
/* CSVR thermostat : new kinetic energy                                       */
/* G. Bussi, D. Donadio and M. Parrinello, J. Chem. Phys. 126, 014101 (2007)  */
/*                                                                            */
/*  K' = c K + (1-c) (K0/Nf) (R^2 + S) + 2 R sqrt( c (1-c) K K0/Nf )          */
/*                                                                            */
/*  c = exp(-1/taut), R normal deviate, S sum of the squares of Nf-1 other    */
/*  normal deviates, that is 2 gamma((Nf-1)/2)                                */
/*                                                                            */
/*  ekin : current kinetic energy K                                           */
/*  ekin0: target average K0 = Nf kB T / 2                                    */
/*  ndeg : degrees of freedom Nf (center of mass excluded)                    */
/*  taut : relaxation time in number of calls, K' is drawn without memory of  */
/*         K (c=0) if taut <= 0.1                                             */
/******************************************************************************/
double csvr_kinetic_energy(double ekin, double ekin0, int ndeg, double taut)
{
    const double c  = (taut>0.1) ? exp(-1.0/taut) : 0.0;
    const double k1 = ekin0/ndeg; /* average per degree of freedom */
    const double R  = box_muller(0.0,1.0);
    const double S  = (ndeg>1) ? 2.0*gamma_random(0.5*(ndeg-1)) : 0.0;

    return c*ekin + (1.0-c)*k1*(R*R+S) + 2.0*R*sqrt(c*(1.0-c)*ekin*k1);
}
