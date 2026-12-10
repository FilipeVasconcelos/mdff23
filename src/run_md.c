#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "md.h"
#include "kinetic.h"
#include "field.h"
#include "integration.h"
#include "timing.h"
#include "restart.h"
//#include <signal.h>
/******************************************************************************/
void run_md(bool ionode, Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo){

    thermo->e_kin=calc_kin(simu->nion,ions);

    if (simu->lverletList) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
    engforce(ionode,simu, simuCell, ions, types, field, md, thermo);
    // the first SCF at t=0 has shifted the dipole history : put back the one of the previous run
    if (md->full_restart) read_restart_dipoles(ionode, simu, ions);

    FILE* fpOSZIFF=fopenp(ionode, "OSZIFF","w");

    printlabel(ionode, "properties at t=0");
    info_thermo(ionode, 0, md->istep_offset, NULL, simuCell, simu, field, md, thermo);
    info_thermo(ionode, 1, md->istep_offset, fpOSZIFF, simuCell, simu, field, md, thermo);
    printlabel(ionode, "starting main MD loop");

    /* ----------------------------------------------------*/
    /*                  MAIN LOOP                          */
    /* ----------------------------------------------------*/
    start_timer(simu->timers, MDSTEP);
    for(md->istep=1; md->istep < md->npas+1; md->istep++) {

        /* --------------------------------- */
        /*     integration / propagators     */
        /* --------------------------------- */
        prop_agate(ionode,simu,simuCell,ions,types,field,md,thermo);
        /* --------------------------------- */
        /*     check_verlet_list             */
        /* --------------------------------- */
        if (simu->lverletList) {
            /* both lists are regenerated together : check on the non-bonded one, or on the coulombic one if there is no non-bonded term */
            if (field->lnonbonded) check_verletlist(ionode, simu, simuCell, ions, field->verlet_nb, field, md);
            else if (field->lcoulombic) check_verletlist(ionode, simu, simuCell, ions, field->verlet_coul, field, md);
        }
        thermo->e_kin=calc_kin(simu->nion,ions);
        /* --------------------------------- */
        /*     rescale velocities in "NVE"   */
        /* --------------------------------- */
        if ( (md->istep) && (md->istep!=md->npas) &&
             ( md->rescale_allowed        )   &&
             ( md->istep < md->nequil     )   &&
             ( md->istep%md->nequilT == 0 ) ) {
            rescale_velocities(ionode,true,simu,md,ions,thermo);
            /* kinetic energy must be consistent with the rescaled velocities
               (otherwise h_tot = e_tot + csvr_conint is not conserved)     */
            thermo->e_kin=calc_kin(simu->nion,ions);
        }

        /* --------------------------------- */
        /*          stdout info              */
        /* --------------------------------- */
        if ( (ionode) && iopnode(md->istep,md->npas,md->nprint) ) {
            info_thermo(ionode, 0, md->istep + md->istep_offset, NULL, simuCell, simu, field, md, thermo);
            writime_step(md->istep, simu->ntimers, simu->timers, MDSTEP);
            mesure_time(simu->timers, MDSTEP);
        }
        /* --------------------------------- */
        /*          OSZIFF info              */
        /* --------------------------------- */
        if ( iopnode(md->istep,md->npas,md->fprint) ) {
            info_thermo(ionode, 1, md->istep + md->istep_offset, fpOSZIFF, simuCell, simu, field, md, thermo);
        }
        /* --------------------------------- */
        /*          CONTFF info              */
        /* --------------------------------- */
        if ( iopnode(md->istep,md->npas,md->cprint) ) {
            write_config(ionode, "CONTFF", "w", simu, simuCell, types, ions,simu->ftrajff, md->istep,CONTFF, simu->coordff);
        }
        /* --------------------------------- */
        /*          TRAJFF info              */
        /* --------------------------------- */
        if ( iopsnode(md->istep,md->npas,md->tprint,md->tstart) ) {
            write_config(ionode, "TRAJFF", "a", simu, simuCell, types, ions,simu->ftrajff, 
                         md->istep-md->tstart, simu->type_traj, simu->coordff);
        }
    }
    /* ----------------------------------------------------*/
    write_config(ionode, "CONTFF", "w", simu, simuCell, types, ions,simu->ftrajff, md->npas, CONTFF, simu->coordff);
    sample_config(ionode,simu,ions,types,"at the end of md");
    if (md->lwrite_restart) write_restart(ionode, simu, ions, md);
    fclosep(ionode,fpOSZIFF);

}


