#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "control.h"
#include "constants.h"
#include "global.h"
#include "cell.h"
#include "timing.h"
#include <signal.h>

void set_global(Global* simu, size_t nion, size_t ntype, char* configname, Cell* C)
{
    simu->nion=nion;
    simu->invnion=((double) 1.0)/((double)nion);
    simu->thirdinvnion=1.0/(3.*(double)nion);
    simu->ntype=ntype;
    simu->rhoN=(double)simu->nion * C->inveOmega;
    strcpy(simu->configname,configname);
}
/******************************************************************************/
Global* init_global(bool ionode, char* filename)
{
    Global* simu;
    simu=malloc(sizeof(Global));
    simu->fposff=0;    // rnn
    simu->ftrajff=0;   // rnn
    simu->type_traj=0; // FF
    simu->coordff=1;  // Cartesian
    /* gen allowed input strings for FORMAFF */
    for (size_t k=0;k<SIZE_ALLOWED_FORMAT_FF;k++){
        strcpy_allwd(k,simu->allwd_format_ff[k],FORMAT_FF);
    }
    simu->skindiff=0.15;
    simu->cutshortrange=0.0; // to be given with a non bonded potential (see init_field)
    simu->cutlongrange=0.0;  // to be given with lcoulombic
    simu->lseed=false;
    simu->seed=0;
    simu->lverletList=false;
    simu->lpstress=false;

    // types of calculation
    simu->lrdf    =false;   // radial distribution function
    simu->lmd     =false;   // molecular dynamics run
    simu->lopt    =false;   // optimisation run
    simu->lstatic =false;   // energy & forces run
    simu->ldist   =false;   // distance table calculation 
    simu->lvib    =false;   // vibrational analysis 
    simu->lefg    =false;   // electric field gradient of TRAJFF configurations
    simu->lvois1  =false;   // first neighbours of TRAJFF configurations

    simu->lreduced=false;
    simu->lreducedN=false;

    global_controlf(ionode,filename,simu);

    simu->cutlrsq=simu->cutlongrange*simu->cutlongrange;
    simu->cutsrsq=simu->cutshortrange*simu->cutshortrange;
    // timers
    simu->ntimers=0;
    printlabel(ionode,"Init Timers");
    add_timers(&simu->ntimers, simu->timers, "engforce");
    add_timers(&simu->ntimers, simu->timers, "    -> nmlj");
    add_timers(&simu->ntimers, simu->timers, "    -> bmhftd");
    add_timers(&simu->ntimers, simu->timers, "    -> coul");
    add_timers(&simu->ntimers, simu->timers, "    -> ewald_dir");
    add_timers(&simu->ntimers, simu->timers, "    -> ewald_rec");
    add_timers(&simu->ntimers, simu->timers, "      -> charge_density");
    add_timers(&simu->ntimers, simu->timers, "      -> struct_fact_rhon");
    add_timers(&simu->ntimers, simu->timers, "    -> get_dipole");
    add_timers(&simu->ntimers, simu->timers, "MD");
    add_timers(&simu->ntimers, simu->timers, "check_verletlist");
    add_timers(&simu->ntimers, simu->timers, "propagator");
    add_timers(&simu->ntimers, simu->timers, "opt_main");
    LSEPARATOR;
    return simu;
}
// ****************************************************************************
void global_controlf(bool ionode,char* filename,Global* simu){
    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_string(ionode,fp,buffer,"fposff",&simu->fposff, FORMAT_FF);
        read_string(ionode,fp,buffer,"ftrajff",&simu->ftrajff, FORMAT_FF);
        read_string(ionode,fp,buffer,"type_traj",&simu->type_traj, TYPE_TRAJ);
        read_string(ionode,fp,buffer,"coordff",&simu->coordff, COORDFF);
        read_bool(ionode,fp,buffer,"lverletList",&simu->lverletList);
        read_bool(ionode,fp,buffer,"lstatic",&simu->lstatic);
        read_bool(ionode,fp,buffer,"lreduced",&simu->lreduced);
        read_bool(ionode,fp,buffer,"lreducedN",&simu->lreducedN);
        read_bool(ionode,fp,buffer,"lrdf",&simu->lrdf);
        read_bool(ionode,fp,buffer,"lmd",&simu->lmd);
        read_bool(ionode,fp,buffer,"lopt",&simu->lopt);
        read_bool(ionode,fp,buffer,"lvib",&simu->lvib);
        read_bool(ionode,fp,buffer,"lefg",&simu->lefg);
        read_bool(ionode,fp,buffer,"lvois1",&simu->lvois1);
        read_bool(ionode,fp,buffer,"ldist",&simu->ldist);
        read_bool(ionode,fp,buffer,"lpstress",&simu->lpstress);
        read_double(ionode,fp,buffer,"skindiff",&simu->skindiff);
        if (strcmp(buffer,"seed") == 0) simu->lseed=true;
        read_int(ionode,fp,buffer,"seed",&simu->seed);
        read_double(ionode,fp,buffer,"cutshortrange",&simu->cutshortrange);
        read_double(ionode,fp,buffer,"cutlongrange",&simu->cutlongrange);
    }
    fclosep(ionode,fp);
    if (simu->lstatic) simu->lverletList=false;

    int ncalc = simu->lmd + simu->lstatic + simu->lopt + simu->lrdf + simu->lvib + simu->lefg + simu->lvois1 + simu->ldist;
    if ( ncalc != 1 ) {
        pError("choose one type of calculation : lmd, lstatic, lopt, lrdf, lvib, lefg, lvois1 or ldist\n");
        exit(1);
    }
}

// ****************************************************************************
void info_global(bool ionode, Global* simu){
    if (ionode) {
        printlabel(true, "Global information");
        if (simu->lvib) {
            printf("Vibrational analysis requested : \n");
            printf("configname                      : %s \n",simu->configname);
            printf("number of types  (ntype)        : %zu\n",simu->ntype);
            printf("number of ions   (nion)         : %zu\n",simu->nion);
            printf("number density   (rhoN)         : %lf\n",simu->rhoN);
            printf("input configurations            : ISCFF \n");
        }
        else if (simu->lefg) {
            printf("Electric field gradient of given configurations requested : \n");
            printf("configname                      : %s \n",simu->configname);
            printf("number of types  (ntype)        : %zu\n",simu->ntype);
            printf("number of ions   (nion)         : %zu\n",simu->nion);
            printf("format input  TRAJFF            : %s \n",simu->allwd_format_ff[simu->fposff]);
        }
        else if (simu->lvois1) {
            printf("First neighbours of given configurations requested : \n");
            printf("format input  TRAJFF            : %s \n",simu->allwd_format_ff[simu->fposff]);
        }
        else if (simu->lrdf) {
            printf("Radial Distribution calculation requested : \n");
            printf("format input  TRAJFF            : %s \n",simu->allwd_format_ff[simu->fposff]);
        }
        else if (simu->lopt) {
            printf("Optimisation requested : \n");
            printf("configname                      : %s \n",simu->configname);
            printf("number of types  (ntype)        : %zu\n",simu->ntype);
            printf("number of ions   (nion)         : %zu\n",simu->nion);
            printf("number density   (rhoN)         : %lf\n",simu->rhoN);
            printf("format input  TRAJFF            : %s \n",simu->allwd_format_ff[simu->fposff]);
            printf("format output ISCFF             : %s \n",simu->allwd_format_ff[simu->ftrajff]);
        }
        else if ((simu->lstatic) || (simu->lmd))  { 
            printf("configname                      : %s \n",simu->configname);
            printf("number of types  (ntype)        : %zu\n",simu->ntype);
            printf("number of ions   (nion)         : %zu\n",simu->nion);
            printf("number density   (rhoN)         : %lf\n",simu->rhoN);
            printf("format input  POSFF             : %s \n",simu->allwd_format_ff[simu->fposff]);
            printf("format output TRAJFF            : %s \n",simu->allwd_format_ff[simu->ftrajff]);
        }
    }
}

