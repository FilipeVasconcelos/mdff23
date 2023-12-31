#include <stdio.h>
#include <stdlib.h>
#include "io.h"
#include "global.h"
#include "constants.h"
#include "config.h"
#include "md.h"
#include "cell.h"
#include "field.h"
#include "thermo.h"

static size_t oszcall;
/******************************************************************************/
ThermoInfo* init_thermo(){
    ThermoInfo* thermo=malloc(sizeof(ThermoInfo));
    thermo->e_kin=0.0;
    thermo->e_nvt=0.0;
    thermo->u_lj=0.0;
    thermo->u_bhmftd=0.0;
    thermo->u_coul=0.0;
    thermo->u_pol=0.0;
    thermo->pvir_lj=0.0;
    thermo->pvir_bhmftd=0.0;
    thermo->pvir_coul=0.0;
    for (int i=0;i<3;i++){
        for(int j=i;j<3;j++){
            thermo->tau_lj[i][j]=0.0;
            thermo->tau_lj[j][i]=0.0;
            thermo->tau_bhmftd[i][j]=0.0;
            thermo->tau_bhmftd[j][i]=0.0;
            thermo->tau_coul[i][j]=0.0;
            thermo->tau_coul[j][i]=0.0;
        }
    }
    return thermo;
}

/******************************************************************************/
void info_thermo(bool ionode, int key, FILE* fp, Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    double iso;
    double l = 3.0 * ((double) simu->nion);
    double temp_r= ( 2.0 * thermo->e_kin ) / ( l * BOLTZ_UNIT );
    double time = ( (double) md->istep ) * md->dt / TIME_UNIT;
    double acell=simuCell->Anorm[0];
    double bcell=simuCell->Anorm[1];
    double ccell=simuCell->Anorm[2];
    double u_vdw=thermo->u_lj+thermo->u_bhmftd;
    double u_tot=u_vdw+thermo->u_coul+thermo->u_pol;
    double e_tot=u_tot+thermo->e_kin;
    double h_tot = e_tot + thermo->e_nvt;
    double pvir_vdw = thermo->pvir_lj + thermo->pvir_bhmftd;
    double pvir_tot = pvir_vdw + thermo->pvir_coul;
    double pressure=(pvir_tot + temp_r * BOLTZ_UNIT * simuCell->inveOmegaPU );
    double tau_vdw[3][3];
    double tau_tot[3][3];
    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            tau_vdw[i][j] = thermo->tau_lj[i][j] + thermo->tau_bhmftd[i][j];
            tau_tot[i][j] = tau_vdw[i][j] + thermo->tau_coul[i][j];
        }
    }
    if ( key == 0 ) { /* stdout */
        if (ionode) {
            printf("\n");
            printf("  Thermodynamic information                    \n" );
            printf("  ---------------------------------------------\n" );
            printf("  step                  = %9d\n"             ,md->istep);
            printf("  time                  = "EE"\n"             ,time);
            printf("  Ekin                  = "EE"\n"            ,thermo->e_kin);
            printf("  Temp                  = "EE"\n"           ,temp_r);
            printf("  Utot                  = "EE"\n"            ,u_tot);
            printf("  Uvdw                  = "EE"\n"            ,u_vdw);
            printf("  Ucoul                 = "EE"\n"           ,thermo->u_coul);
            printf("  Upol                  = "EE"\n"            ,thermo->u_pol);
            printf("  Pressure              = "EE"\n"         ,pressure);
            printf("  Pvirvdw               = "EE"\n"         ,pvir_vdw);
            printf("  Pvircoul              = "EE"\n"        ,thermo->pvir_coul);
            printf("  volume                = "EE"\n",   simuCell->Omega);
            printf("  a cell                = "EE"\n"            ,acell);
            printf("  b cell                = "EE"\n"            ,bcell);
            printf("  c cell                = "EE"\n"            ,ccell);
            printf("  ---------------------------------------------\n" );
            printf("  Etot                  = "EE"\n"            ,e_tot);
            printf("  Htot                  = "EE"\n"            ,h_tot);
            printf("\n");
            if ( (field->lnonbonded) && (field->lcoulombic) && (simu->lpstress) ) {
                printf("  ---------------------------------------------\n" );
                printf("  non_bonded stress tensor :                   \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "tt3"\n",tau_vdw[i][0],tau_vdw[i][1],tau_vdw[i][2]);
                        iso+=tau_vdw[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "ee "("ee")\n",iso/3.0,iso*simu->thirdinvnion);
                putchar('\n');
                printf("  ---------------------------------------------\n" );
                printf("  electrostatic stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "tt3"\n",thermo->tau_coul[i][0],thermo->tau_coul[i][1],thermo->tau_coul[i][2]);
                        iso+=thermo->tau_coul[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "ee "("ee")\n",iso/3.0,iso*simu->thirdinvnion);
                putchar('\n');
                printf("  ---------------------------------------------\n" );
                printf("  total stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "tt3"\n",tau_tot[i][0],tau_tot[i][1],tau_tot[i][2]);
                    iso+=tau_tot[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "ee "("ee")\n",iso/3,iso*simu->thirdinvnion);
                putchar('\n');
            }
            else {
                printf("  ---------------------------------------------\n" );
                printf("  total stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "tt3"\n",tau_tot[i][0],tau_tot[i][1],tau_tot[i][2]);
                    iso+=tau_tot[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "ee "("ee")\n",iso/3,iso*simu->thirdinvnion);
                putchar('\n');
            }

        }
    }
    else if (key==1) { /* OSZIFF */
        if (ionode) {
            if ((oszcall)%10==0) {
                BSEPF(fp);
                fprintf(fp,OSZHEADER);
                BSEPF(fp);
            }
            fprintf(fp,"%7d"ee6"\n",md->istep,time,e_tot,thermo->e_kin,u_tot,u_vdw,thermo->u_coul);
            fprintf(fp,"%7d"ee6"\n",md->istep,temp_r,pressure,pvir_vdw,thermo->pvir_coul,simuCell->Omega,h_tot);
            oszcall+=1;
        }
    }
}
