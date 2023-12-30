#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "md.h"

/******************************************************************************/
void init_md(bool ionode, char* filename, MDInfo* md, IonType* types){

    // default values
    strcpy(md->allwd_integrator[0],"nve-lf");
    strcpy(md->allwd_integrator[1],"nve-vv");
    strcpy(md->allwd_integrator[2],"nvt-nhcn");
    /* gen allowed rescale integrator */
    md->allwd_rescale_integrator[0]=1;
    md->egrator=1; /* nve-vv */
    md->nprint=1;
    md->fprint=1;
    md->cprint=1000;
    md->tprint=1000;
    md->tstart=0;
    md->nequil=0;
    md->nequilT=1;

    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_string(ionode,fp,buffer,"integrator",&md->egrator, INTEGRATOR);
        read_double(ionode,fp,buffer,"dt",&md->dt);
        read_double(ionode,fp,buffer,"temp",&md->temp);
        read_double(ionode,fp,buffer,"tauTberendsen",&md->tauTberendsen);
        read_double(ionode,fp,buffer,"timesca_thermo",&md->timesca_thermo);
        read_double(ionode,fp,buffer,"timesca_baro",&md->timesca_baro);
        read_int(ionode,fp,buffer,"npas",&md->npas);
        read_int(ionode,fp,buffer,"nprint",&md->nprint);
        read_int(ionode,fp,buffer,"fprint",&md->fprint);
        read_int(ionode,fp,buffer,"cprint",&md->cprint);
        read_int(ionode,fp,buffer,"tprint",&md->tprint);
        read_int(ionode,fp,buffer,"tstart",&md->tstart);
        read_int(ionode,fp,buffer,"nequil",&md->nequil);
        read_int(ionode,fp,buffer,"nequilT",&md->nequilT);
        read_int(ionode,fp,buffer,"nhc_n",&md->nhc_n);
        read_int(ionode,fp,buffer,"nhc_mults",&md->nhc_mults);
        read_int(ionode,fp,buffer,"nhc_yosh_order",&md->nhc_yosh_order);
    }
    fclosep(ionode,fp);

    /* tauTberendsen == dt => simple velocity rescale */
    if ( (md->nequil > 0 ) && (md->tauTberendsen==0.0)) md->tauTberendsen=md->dt;

    md->temp           = md->temp           * BOLTZ_UNIT ; // temp = kB * T
    md->dt             = md->dt             * TIME_UNIT  ; // angstrom*(atomicmassunit/eV)** 0.5  <= ps
    md->tauTberendsen  = md->tauTberendsen  * TIME_UNIT  ;
    md->timesca_thermo = md->timesca_thermo * TIME_UNIT  ;
    if (md->egrator == 0 && md->nequil >0 ){
        md->lleapequi=true;
        md->egrator=1; /* switch to nve-vv */
    }
    md->rescale_allowed=false;
    for (int i =0;i<ALLWD_RESCALE_INTEGRATOR;i++){
        if ( md->egrator == md->allwd_rescale_integrator[i] ) md->rescale_allowed=true;
    }
    //if (lrdf) return 0;
    //if ( tprint > 0  && access( "TRAJFF", F_OK ) == 0 ) {
    // if trajectory requested and TRAJFF exists
    //    remove("TRAJFF");
    //}

}
/******************************************************************************/
void info_md(bool ionode, MDInfo md){
    if (ionode) {
        SEPARATOR;
        printf("md info \n");
        LSEPARATOR;
        printf("egrator               = %d\n", md.egrator);
        printf("integrator            = %s\n", md.allwd_integrator[md.egrator]);
        printf("temperature           = %.5f (K) \n", md.temp/BOLTZ_UNIT);
        printf("dt                    = %.5f (ps)\n", md.dt/TIME_UNIT);
        printf("tauTberendsen         = %.5f (ps)\n", md.tauTberendsen/TIME_UNIT);
        printf("npas                  = %d \n", md.npas );
        printf("nprint                = %d \n", md.nprint );
        printf("nequil                = %d \n", md.nequil );
        printf("nequilT               = %d \n", md.nequilT );
        putchar('\n');
    }
}

/******************************************************************************/
void run_md(bool ionode, Global simu, MDInfo md, Ion* ions, ThermoInfo* thermo){

    thermo->e_kin=calc_kin(simu.nion,ions);

#ifdef DEBUG_MD
    sample_config(0);
#endif

    if(ionode){
        SEPARATOR;
        printf("properties at t=0\n");
        SEPARATOR;
        putchar('\n');
    }
    /* energy, field, forces */
//    engforce();

//    info_thermo(0,NULL); /* at t=0 */

    if( (ionode) && (md.npas>0)){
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
    for(md.istep=1; md.istep < md.npas+1; md.istep++) {

#ifdef DEBUG_MD
    sample_config(0);
#endif
        /* --------------------------------- */
        /*     integration / propagators     */
        /* --------------------------------- */
     //   prop_agate(istep);
        /* --------------------------------- */
        /*     check_verlet_list             */
        /* --------------------------------- */
    //    if (lverletL) check_verletlist();
        /* --------------------------------- */
        /*     rescale velocities in "NVE"   */
        /* --------------------------------- */
        if ( ( md.rescale_allowed    ) &&
             ( md.istep < md.nequil     ) &&
             ( md.istep%md.nequilT == 0 ) ) rescale_velocities(ionode,false,simu,md,ions); 
        /* --------------------------------- */
        /*          stdout info              */
        /* --------------------------------- */
        if ( iopnode(md.istep,md.npas,md.nprint) ) {
            // md step timing info
//            statime(1);
//            mestime(&mdstepCPUtime,1,0);
//            writime("MD",istep,1,0);
//            statime(0);
            // md step thermodynamic info
            info_thermo(0,NULL); /*STDOUT*/
        }
        /* --------------------------------- */
        /*          OSZIFF info              */
        /* --------------------------------- */
        if ( iopnode(md.istep,md.npas,md.fprint) ) {
            info_thermo(1,fpOSZIFF);         /* OSZIFF */
        }
        /* --------------------------------- */
        /*          CONTFF info              */
        /* --------------------------------- */
        if ( iopnode(md.istep,md.npas,md.cprint) ) {
            write_config("CONTFF",'w');
        }
        /* --------------------------------- */
        /*          TRAJFF info              */
        /* --------------------------------- */
        if ( iopsnode(md.istep,md.npas,md.tprint,md.tstart) ) {
            write_config("TRAJFF",'a');         /* TRAJFF */
        }
    }
    /* ----------------------------------------------------*/
    write_config("CONTFF",'w');
    fclosep(ionode,fpOSZIFF);
}


