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
/* leap-frog : r(t-dt) = r(t) - v(t) dt                                       */
static void set_leap_frog_start(Global* simu, MDInfo* md, Ion* ions){
    for (int ia=0;ia<simu->nion;ia++){
        ions[ia].rxs = ions[ia].rx - ions[ia].vx * md->dt;
        ions[ia].rys = ions[ia].ry - ions[ia].vy * md->dt;
        ions[ia].rzs = ions[ia].rz - ions[ia].vz * md->dt;
    }
}

/******************************************************************************/
void run_md(bool ionode, Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo){

    thermo->e_kin=calc_kin(simu->nion,ions);

    if (simu->lverletList) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
    engforce(ionode,simu, simuCell, ions, types, field, md, thermo);
    // the first SCF at t=0 has shifted the dipole history : put back the one of the previous run
    if (md->full_restart) read_restart_dipoles(ionode, simu, ions);
    /* nve-be : f(t-dt) at the first step taken as f(0) */
    if (md->egrator == 5) {
        for (int ia=0;ia<simu->nion;ia++){
            ions[ia].fxs=ions[ia].fx; ions[ia].fys=ions[ia].fy; ions[ia].fzs=ions[ia].fz;
        }
    }
    /* nve-lf : first leap value r(t-dt) = r(t) - v(t) dt (as in mdff) */
    if (md->egrator == 0) set_leap_frog_start(simu, md, ions);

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

        /* nve-lfq (or nve-lf with nequil) : leap-frog after the nve-vv equilibration */
        if ( md->lleapequi && md->istep >= md->nequil ) {
            md->egrator   = 0;
            md->lleapequi = false;
            md->rescale_allowed = false;
            set_leap_frog_start(simu, md, ions);
            if (ionode) printf("  step %d : end of equilibration, switch to leap-frog (nve-lf)\n", md->istep);
        }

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
        /*     rescale volume (NPE equil)    */
        /* --------------------------------- */
        if ( (md->egrator == 9) && (md->istep!=md->npas) &&
             ( md->istep < md->nequil     )   &&
             ( md->istep%md->nequilT == 0 ) ) {
            rescale_volume(ionode,simu,simuCell,ions,field,md,thermo);
        }
        /* --------------------------------- */
        /*     Andersen collisions (NVT)     */
        /* --------------------------------- */
        if (md->egrator == 7) {
            andersen_velocities(simu,md,ions);
            thermo->e_kin=calc_kin(simu->nion,ions);
        }
        /* --------------------------------- */
        /*  on-the-fly properties (MSD,VACF) */
        /* --------------------------------- */
        if ( (md->istep % md->npropr == 0) && (md->istep > md->npropr_start) ) {
            if (md->lmsd)  msd_sample (md->msd,  ions);
            if (md->lvacf) vacf_sample(md->vacf, ions);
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
    if (md->lmsd)  write_msd (ionode, md->msd);
    if (md->lvacf) write_vacf(ionode, md->vacf);
    fclosep(ionode,fpOSZIFF);

}


