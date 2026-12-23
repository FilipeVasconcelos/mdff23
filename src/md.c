#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "io.h"
#include "control.h"
#include "constants.h"
#include "config.h"
#include "kinetic.h"
#include "md.h"
#include "thermo.h"
#include "check_string.h"

/******************************************************************************/
void init_md(bool ionode, char* filename, Global* simu, MDInfo* md, IonType* types){

    if (simu->lrdf) return ;
    // default values
    //allwd_integrator
    for (size_t k=0;k<SIZE_ALLOWED_INTEGRATOR;k++){
        strcpy_allwd(k,md->allwd_integrator[k],INTEGRATOR);
    }
    /* gen allowed rescale integrator : nve-vv, nve-be, npe-vv (as in mdff) */
    md->allwd_rescale_integrator[0]=1;
    md->allwd_rescale_integrator[1]=5;
    md->allwd_rescale_integrator[2]=9;
    md->dt=0.0;
    md->temp=0.0;
    md->npas=0;
    md->istep=0;
    md->egrator=1; /* nve-vv */
    md->nprint=1;
    md->fprint=1;
    md->cprint=1000;
    md->tprint=1000;
    md->tstart=0;
    md->lwrite_restart=false;
    md->full_restart=false;
    md->istep_offset=0;
    md->nequil=0;
    md->nequilT=1;
    md->tauTberendsen=0.0;
    md->lcsvr   =false;   // stochastic rescaling 
    md->taucsvr=0.0;
    md->annealing=1.0;
    md->nuandersen=0.0;
    md->tauPberendsen=0.0;
    md->setvel=0;
    md->lmsd=false;
    md->lvacf=false;
    md->npropr=1;
    md->npropr_start=0;
    md->msd=NULL;
    md->vacf=NULL;
    md->lleapequi=false;
    // same defaults as mdff (Fortran, md_default_tag)
    md->nhc_n=2;
    md->nhc_yosh_order=1;
    md->nhc_mults=1;
    md->timesca_thermo=1.0;
    md->timesca_baro=1.0;
    md->press=0.0;
    md->xe=0.0;
    md->ve=0.0;


    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_string(ionode,fp,buffer,"integrator",&md->egrator, INTEGRATOR);
        read_double(ionode,fp,buffer,"dt",&md->dt);
        read_double(ionode,fp,buffer,"temp",&md->temp);
        read_double(ionode,fp,buffer,"tauTberendsen",&md->tauTberendsen);
        read_double(ionode,fp,buffer,"taucsvr",&md->taucsvr);
        read_double(ionode,fp,buffer,"annealing",&md->annealing);
        read_double(ionode,fp,buffer,"nuandersen",&md->nuandersen);
        read_double(ionode,fp,buffer,"tauPberendsen",&md->tauPberendsen);
        read_string(ionode,fp,buffer,"setvel",&md->setvel, SETVEL);
        read_bool(ionode,fp,buffer,"lmsd",&md->lmsd);
        read_bool(ionode,fp,buffer,"lvacf",&md->lvacf);
        read_int(ionode,fp,buffer,"npropr",&md->npropr);
        read_int(ionode,fp,buffer,"npropr_start",&md->npropr_start);
        read_bool(ionode,fp,buffer,"lcsvr",&md->lcsvr);
        read_bool(ionode,fp,buffer,"lwrite_restart",&md->lwrite_restart);
        read_bool(ionode,fp,buffer,"full_restart",&md->full_restart);
        read_double(ionode,fp,buffer,"timesca_thermo",&md->timesca_thermo);
        read_double(ionode,fp,buffer,"timesca_baro",&md->timesca_baro);
        read_double(ionode,fp,buffer,"press",&md->press);
        read_int(ionode,fp,buffer,"npas",&md->npas);
        read_int(ionode,fp,buffer,"nprint",&md->nprint);
        read_int(ionode,fp,buffer,"fprint",&md->fprint);
        read_int(ionode,fp,buffer,"cprint",&md->cprint);
        read_int(ionode,fp,buffer,"tprint",&md->tprint);
        read_int(ionode,fp,buffer,"tstart",&md->tstart);
        read_int(ionode,fp,buffer,"nequil",&md->nequil);
        read_int(ionode,fp,buffer,"nequilT",&md->nequilT);
        read_int(ionode,fp,buffer,"nequil_period",&md->nequilT); /* same keyword as mdff */
        read_int(ionode,fp,buffer,"nhc_n",&md->nhc_n);
        read_int(ionode,fp,buffer,"nhc_mults",&md->nhc_mults);
        read_int(ionode,fp,buffer,"nhc_yosh_order",&md->nhc_yosh_order);
    }
    fclosep(ionode,fp);
    if (md->nhc_n < 1) {
        if (ionode) fprintf(stderr,"ERROR: nhc_n must be >= 1\n");
        exit(-1);
    }

    /* annealing (quench) : rescaling at each step of the run, as in mdff */
    if (md->annealing != 1.0) {
        md->nequil=md->npas;
        md->nequilT=1;
    }
    /* tauTberendsen == dt => simple velocity rescale */
    // also needed when nequil == 0 : init_velocities rescales with tauTberendsen
    if (md->tauTberendsen==0.0) md->tauTberendsen=md->dt;
    if (md->tauPberendsen==0.0) md->tauPberendsen=md->dt;
    if (md->egrator == 7 && md->nuandersen <= 0.0) {
        if (ionode) fprintf(stderr,"ERROR: integrator nvt-and needs nuandersen > 0 (ps^-1)\n");
        exit(-1);
    }

    md->temp           *= BOLTZ_UNIT ; // temp = kB * T
    md->dt             *= TIME_UNIT  ; // angstrom*(atomicmassunit/eV)** 0.5  <= ps
    md->tauTberendsen  *= TIME_UNIT  ;
    md->tauPberendsen  *= TIME_UNIT  ;
    md->taucsvr        *= TIME_UNIT  ;
    md->timesca_thermo *= TIME_UNIT  ;
    md->timesca_baro   *= TIME_UNIT  ;
    md->press          *= PRESS_UNIT ; // eV/A^3 <= GPa

    /* nve-lfq (mdff name) : nve-vv during the nequil equilibration steps, then leap-frog.
       nve-lf with nequil > 0 does the same (leap-frog has no velocity rescaling) */
    if (md->egrator == 6) md->egrator = 0;
    if (md->egrator == 0 && md->nequil >0 ){
        md->lleapequi=true;
        md->egrator=1; /* switch to nve-vv */
    }
    md->rescale_allowed=false;
    for (size_t i =0;i<SIZE_ALLOWED_RESCALE_INTEGRATOR;i++){
        if ( md->egrator == md->allwd_rescale_integrator[i] ) md->rescale_allowed=true;
    }
    if (!md->fprint) {
        md->fprint=1;
        printf("fprint : cannot be 0 changed to 1\n");
    }

    if (md->egrator == 3 ) md->nhc_n=1; // nvt-nh : one thermostat
    if (md->egrator == 8 ) md->nhc_n=2; // nvt-nhc2 : chain of two thermostats
    if (md->egrator == 2 || md->egrator == 3 || md->egrator == 4 || md->egrator == 8 ){
        md->vxi=malloc(md->nhc_n*sizeof(*md->vxi));
        md->xi=malloc(md->nhc_n*sizeof(*md->xi));
        for (int inhc=0;inhc < md->nhc_n;inhc++){
            md->vxi[inhc]=0.0;
            md->xi[inhc]=0.0;
        }
    }
    if (md->egrator == 4 ){
        md->vxib=malloc(md->nhc_n*sizeof(*md->vxib));
        md->xib=malloc(md->nhc_n*sizeof(*md->xib));
        for (int inhc=0;inhc < md->nhc_n;inhc++){
            md->vxib[inhc]=0.0;
            md->xib[inhc]=0.0;
        }
    }

    //if trajectory requested and TRAJFF exists
    if ( md->tprint > 0  && access( "TRAJFF", F_OK ) == 0 ) {
        remove("TRAJFF");
    }
    info_md(ionode, simu->lstatic, md);

    /* on-the-fly properties (as mdff msd.f90 / vacf.f90) */
    if ( (md->lmsd || md->lvacf) && md->npropr < 1 ) {
        if (ionode) fprintf(stderr,"ERROR: npropr must be >= 1 with lmsd or lvacf\n");
        exit(-1);
    }
    if (!simu->lstatic) {
        if (md->lmsd)  md->msd  = init_msd (ionode, filename, simu, md->dt, md->npropr);
        if (md->lvacf) md->vacf = init_vacf(ionode, filename, simu, md->dt, md->npropr);
    }

}
void free_md(MDInfo* md){
    if (md->msd)  free_msd(md->msd);
    if (md->vacf) free_vacf(md->vacf);
    if (md->egrator==2 || md->egrator==3 || md->egrator==4 || md->egrator==8) {
        free(md->vxi);
        free(md->xi);
    }
    if (md->egrator==4) {
        free(md->vxib);
        free(md->xib);
    }
}
/******************************************************************************/
void info_md(bool ionode, bool lstatic, MDInfo* md)
{
    if (ionode) {
        printlabel(true, "MD info");
        if (lstatic) printf("static  calculation ....boring\n");
        if (lstatic) return;
        if (md->egrator == 0) printf("NVE ensemble --- leap-frog integrator\n");
        if (md->egrator == 1 && md->lleapequi) printf("NVE ensemble --- velocity verlet (equilibration) then leap-frog integrator\n");
        if (md->egrator == 1 && !md->lleapequi) printf("NVE ensemble --- velocity verlet integrator\n");
        if (md->egrator == 5) printf("NVE ensemble --- beeman integrator\n");
        if (md->egrator == 7) {
            printf("NVT ensemble --- velocity verlet integrator\n");
            printf("  + Andersen thermostat (stochastic collisions)\n");
            printf("collision frequency  : nuandersen = %.5f ps^-1\n",md->nuandersen);
        }
        if (md->egrator == 8) {
            printf("NVT ensemble --- velocity verlet integrator\n");
            printf("  + Nose Hoover chain of two thermostats (Frenkel and Smit, case study 25)\n");
            printf("time scale thermostat: timesca_thermo = "FORMAT_ee(1)" ps\n",md->timesca_thermo/TIME_UNIT);
        }
        if (md->egrator == 9) {
            printf("NPE ensemble --- velocity verlet integrator\n");
            printf("  + Berendsen barostat during the nequil equilibration steps\n");
            printf("pressure                                    = %.5f (GPa)\n", md->press/PRESS_UNIT);
            printf("tauPberendsen                               = %.5f (ps)\n", md->tauPberendsen/TIME_UNIT);
        }
        if (md->setvel == 1) printf("initial velocities from a uniform distribution (setvel Uniform)\n");
        if (md->egrator == 2) printf("NVT ensemble --- velocity verlet integrator\n");
        if (md->egrator == 3) printf("NVT ensemble --- velocity verlet integrator\n");
        if (md->egrator == 3) {
            printf("  + Nose Hoover thermostat (one thermostat, no chain)\n");
            printf("time scale thermostat: timesca_thermo = "FORMAT_ee(1)" ps\n",md->timesca_thermo/TIME_UNIT);
        }
        if (md->egrator == 4) {
            printf("NPT ensemble --- velocity verlet integrator (isotropic cell)\n");
            printf("  + Nose Hoover chain N thermostat and barostat (Martyna, Tobias, Klein)\n");
            printf("time scale thermostat: timesca_thermo = "FORMAT_ee(1)" ps\n",md->timesca_thermo/TIME_UNIT);
            printf("time scale barostat  : timesca_baro   = "FORMAT_ee(1)" ps\n",md->timesca_baro/TIME_UNIT);
            printf("pressure                                    = %.5f (GPa)\n", md->press/PRESS_UNIT);
        }
        if (md->egrator == 2) {
            printf("  + Nose Hoover chain N thermostat  (see Martyna et al.)\n");
            printf("time scale thermostat: timesca_thermo = "FORMAT_ee(1)" ps\n",md->timesca_thermo/TIME_UNIT);
        }
        if (!md->nequil) {
            printf("with no equilibration\n");
        } else {
            if (md->lcsvr && md->rescale_allowed) {
                printf("with equilibration:\n stochastic velocity rescaling (CSVR, Bussi et al. JCP 126, 014101 (2007))\n");
                printf(" canonical sampling during the nequil first steps, conserved quantity : Htot\n");
            } else {
                printf("with equilibration:\n berendsen scaling ( is not canonical ...and so NVE)\n");
            }
            if (md->lcsvr && !md->rescale_allowed) printf("WARNING lcsvr only works with integrator nve-vv : ignored\n");
            if (md->egrator==0) printf("WARNING WITH nve-lf no equilibration possible\n");
        }
        printf("npas                                        = %d \n", md->npas );
        printf("dt                                          = %.5f (ps)\n", md->dt/TIME_UNIT);
        printf("time range                                  = %.5f (ps)\n", md->dt * md->npas / TIME_UNIT);
        printf("temperature                                 = %.5f (K) \n", md->temp/BOLTZ_UNIT);
        printf("nequil                                      = %d \n", md->nequil );
        printf("equilibration period                        = %d \n", md->nequilT );
        if ( md->annealing != 1.0 ) {
            printf("annealing (v *= annealing at each step)     = %.8f \n", md->annealing);
        }
        else if ( md->nequil ) {
            if (md->lcsvr) {
                printf("taucsvr                                     = %.5f (ps)\n", md->taucsvr/TIME_UNIT); 
            }
            else { 
                printf("tauTberendsen                               = %.5f (ps)\n", md->tauTberendsen/TIME_UNIT); 
            }
        }
        printf("nprint (thermo) periodicity                 = %d \n", md->nprint );
        printf("cprint (save CONTFF) periodicity            = %d \n", md->cprint );
        printf("tprint (save trajectory) periodicity        = %d \n", md->tprint );
        putchar('\n');
    }

}

