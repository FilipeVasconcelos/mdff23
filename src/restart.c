#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "restart.h"

#define RESTART_FILE "RESTART"

/******************************************************************************/
/* write the state needed to continue a MD run exactly                       */
/******************************************************************************/
void write_restart(bool ionode, Global* simu, Ion* ions, MDInfo* md){
    if (!ionode) return;
    FILE* fp=fopen(RESTART_FILE,"w");
    if (fp==NULL) { pError("cannot open RESTART for writing\n"); exit(-1); }
    fprintf(fp,"%zu %d\n",simu->nion, md->istep_offset + md->npas);
    for (int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%.17e %.17e %.17e %.17e %.17e %.17e\n",
                ions[ia].rx,ions[ia].ry,ions[ia].rz,ions[ia].vx,ions[ia].vy,ions[ia].vz);
    }
    int nhc = (md->egrator==2 || md->egrator==8) ? md->nhc_n : 0;
    fprintf(fp,"%d\n",nhc);
    for (int i=0;i<nhc;i++) fprintf(fp,"%.17e %.17e\n",md->xi[i],md->vxi[i]);
    fprintf(fp,"%d\n",MAX_EXTRAPOLATE_ORDER+1);
    for (int ia=0;ia<simu->nion;ia++){
        for (int k=0;k<MAX_EXTRAPOLATE_ORDER+1;k++){
            fprintf(fp,"%.17e %.17e %.17e ",ions[ia].dipia_ind[k][0],ions[ia].dipia_ind[k][1],ions[ia].dipia_ind[k][2]);
        }
        fputc('\n',fp);
    }
    fclose(fp);
    printf("  RESTART written (step %d)\n",md->istep_offset + md->npas);
}

/******************************************************************************/
static FILE* open_restart(bool ionode, size_t nion, int* istep){
    FILE* fp=fopen(RESTART_FILE,"r");
    if (fp==NULL) { pError("full_restart : RESTART file not found\n"); exit(-1); }
    size_t n;
    if (fscanf(fp,"%zu %d",&n,istep)!=2 || n!=nion) {
        pError("full_restart : RESTART does not match POSFF (number of ions)\n"); exit(-1);
    }
    return fp;
}

/******************************************************************************/
/* positions, velocities, thermostat : before the first force calculation    */
/******************************************************************************/
void read_restart_state(bool ionode, Global* simu, Ion* ions, MDInfo* md){
    int istep,nhc;
    FILE* fp=open_restart(ionode,simu->nion,&istep);
    for (int ia=0;ia<simu->nion;ia++){
        if (fscanf(fp,"%lf %lf %lf %lf %lf %lf",&ions[ia].rx,&ions[ia].ry,&ions[ia].rz,
                                                &ions[ia].vx,&ions[ia].vy,&ions[ia].vz)!=6) {
            pError("full_restart : error reading positions/velocities\n"); exit(-1);
        }
    }
    if (fscanf(fp,"%d",&nhc)!=1) { pError("full_restart : error reading thermostat\n"); exit(-1); }
    for (int i=0;i<nhc;i++){
        double xi,vxi;
        if (fscanf(fp,"%lf %lf",&xi,&vxi)!=2) { pError("full_restart : error reading thermostat\n"); exit(-1); }
        if ((md->egrator==2 || md->egrator==8) && i<md->nhc_n) { md->xi[i]=xi; md->vxi[i]=vxi; }
    }
    if ( (md->egrator==2 || md->egrator==8) && (nhc!=md->nhc_n) && ionode )
        printf("WARNING : RESTART thermostat chain length %d differs from nhc_n %d\n",nhc,md->nhc_n);
    fclose(fp);
    md->istep_offset=istep;
    if (ionode) printf("  full restart from RESTART (step %d)\n",istep);
}

/******************************************************************************/
/* induced dipoles of the previous steps (ASPC) : after the first SCF at t=0 */
/* so that the history is the same as in an uninterrupted run                */
/******************************************************************************/
void read_restart_dipoles(bool ionode, Global* simu, Ion* ions){
    int istep,nhc,nord;
    double dummy;
    FILE* fp=open_restart(ionode,simu->nion,&istep);
    for (int i=0;i<6*simu->nion;i++) if (fscanf(fp,"%lf",&dummy)!=1) exit(-1);
    if (fscanf(fp,"%d",&nhc)!=1) exit(-1);
    for (int i=0;i<2*nhc;i++) if (fscanf(fp,"%lf",&dummy)!=1) exit(-1);
    if (fscanf(fp,"%d",&nord)!=1 || nord!=MAX_EXTRAPOLATE_ORDER+1) {
        pError("full_restart : error reading induced dipoles\n"); exit(-1);
    }
    for (int ia=0;ia<simu->nion;ia++){
        for (int k=0;k<nord;k++){
            if (fscanf(fp,"%lf %lf %lf",&ions[ia].dipia_ind[k][0],&ions[ia].dipia_ind[k][1],&ions[ia].dipia_ind[k][2])!=3){
                pError("full_restart : error reading induced dipoles\n"); exit(-1);
            }
        }
    }
    fclose(fp);
}
