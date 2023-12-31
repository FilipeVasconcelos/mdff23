#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "md.h"
#include "kinetic.h"
#include "field.h"
#include "integration.h"
//#include <signal.h>

/******************************************************************************/
void run_md(bool ionode, Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo, char* controlfile){

    //printf("debug inside run_md\n");
    thermo->e_kin=calc_kin(simu->nion,ions);

#ifdef DEBUG_MD
    sample_config(0);
#endif

    if(ionode){
        SEPARATOR;
        printf("properties at t=0\n");
        SEPARATOR;
        putchar('\n');
    }

    field->nmlj=malloc(sizeof(NmljInfo));
    if ( field->lnmlj) init_nmlj(ionode, controlfile, simu, simuCell, types, field, thermo);
    if (simu->lverletL) {
        if (field->lnonbonded) check_verletlist(ionode, simu, simuCell, ions, field->verlet_nb, field, md);
    }
    //if ( (fiel->lbhmft) || (field->lbhmftd) ) init_bhmftd(controlfn);
    /* energy, field, forces */
    engforce(simu, simuCell, ions, field, thermo);

    info_thermo(ionode, 0, NULL, simuCell, simu, field, md, thermo);

    if( (ionode) && (md->npas>0)){
        SEPARATOR;
        printf("starting main MD loop\n");
        SEPARATOR;
        putchar('\n');
    }
    FILE* fpOSZIFF=fopenp(ionode, "OSZIFF","w");
    /* ----------------------------------------------------*/
    /*                  MAIN LOOP                          */
    /* ----------------------------------------------------*/
    //statime(0); /* md */
    for(md->istep=1; md->istep < md->npas+1; md->istep++) {

#ifdef DEBUG_MD
    sample_config(0);
#endif
        /* --------------------------------- */
        /*     integration / propagators     */
        /* --------------------------------- */
        prop_agate(simu,simuCell,ions,field,md,thermo);
        /* --------------------------------- */
        /*     check_verlet_list             */
        /* --------------------------------- */
        if (simu->lverletL) {
            if (field->lnonbonded) check_verletlist(ionode, simu, simuCell, ions, field->verlet_nb, field, md);
        }

        /* --------------------------------- */
        /*     rescale velocities in "NVE"   */
        /* --------------------------------- */
        if ( ( md->rescale_allowed    ) &&
             ( md->istep < md->nequil     ) &&
             ( md->istep%md->nequilT == 0 ) ) rescale_velocities(ionode,false,simu,md,ions); 

        /* --------------------------------- */
        /*          stdout info              */
        /* --------------------------------- */
        if ( iopnode(md->istep,md->npas,md->nprint) ) {
            // md step timing info
//            statime(1);
//            mestime(&mdstepCPUtime,1,0);
//            writime("MD",istep,1,0);
//            statime(0);
            // md step thermodynamic info
            info_thermo(ionode, 0, NULL, simuCell, simu, field, md, thermo);
        }
        /* --------------------------------- */
        /*          OSZIFF info              */
        /* --------------------------------- */
        if ( iopnode(md->istep,md->npas,md->fprint) ) {
            info_thermo(ionode, 1, fpOSZIFF, simuCell, simu, field, md, thermo);
        }
        /* --------------------------------- */
        /*          CONTFF info              */
        /* --------------------------------- */
        if ( iopnode(md->istep,md->npas,md->cprint) ) {
            write_config(ionode, "CONTFF", "w", simuCell, simu, types, ions);
        }
        /* --------------------------------- */
        /*          TRAJFF info              */
        /* --------------------------------- */
        if ( iopsnode(md->istep,md->npas,md->tprint,md->tstart) ) {
            write_config(ionode, "TRAJFF", "a", simuCell, simu, types, ions);
        }
    }
    /* ----------------------------------------------------*/
    write_config(ionode, "CONTFF", "w", simuCell, simu, types, ions);
    fclosep(ionode,fpOSZIFF);

    free(field->nmlj);
}


