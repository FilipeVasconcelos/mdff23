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
            printf("  time                  = "FORMAT_EE(1)"\n"             ,time);
            printf("  Ekin                  = "FORMAT_EE(1)"\n"            ,thermo->e_kin);
            printf("  Temp                  = "FORMAT_EE(1)"\n"           ,temp_r);
            printf("  Utot                  = "FORMAT_EE(1)"\n"            ,u_tot);
            printf("  Uvdw                  = "FORMAT_EE(1)"\n"            ,u_vdw);
            printf("  Ucoul                 = "FORMAT_EE(1)"\n"           ,thermo->u_coul);
            printf("  Upol                  = "FORMAT_EE(1)"\n"            ,thermo->u_pol);
            printf("  Pressure              = "FORMAT_EE(1)"\n"         ,pressure);
            printf("  Pvirvdw               = "FORMAT_EE(1)"\n"         ,pvir_vdw);
            printf("  Pvircoul              = "FORMAT_EE(1)"\n"        ,thermo->pvir_coul);
            printf("  volume                = "FORMAT_EE(1)"\n",   simuCell->Omega);
            printf("  a cell                = "FORMAT_EE(1)"\n"            ,acell);
            printf("  b cell                = "FORMAT_EE(1)"\n"            ,bcell);
            printf("  c cell                = "FORMAT_EE(1)"\n"            ,ccell);
            printf("  ---------------------------------------------\n" );
            printf("  Etot                  = "FORMAT_EE(1)"\n"            ,e_tot);
            printf("  Htot                  = "FORMAT_EE(1)"\n"            ,h_tot);
            printf("\n");
            if ( (field->lnonbonded) && (field->lcoulombic) && (simu->lpstress) ) {
                printf("  ---------------------------------------------\n" );
                printf("  non_bonded stress tensor :                   \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "FORMAT_TAU(3)"\n",tau_vdw[i][0],tau_vdw[i][1],tau_vdw[i][2]);
                        iso+=tau_vdw[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "FORMAT_ee(1) "("FORMAT_ee(1)")\n",iso/3.0,iso*simu->thirdinvnion);
                putchar('\n');
                printf("  ---------------------------------------------\n" );
                printf("  electrostatic stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "FORMAT_TAU(3)"\n",thermo->tau_coul[i][0],thermo->tau_coul[i][1],thermo->tau_coul[i][2]);
                        iso+=thermo->tau_coul[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "FORMAT_ee(1) "("FORMAT_ee(1)")\n",iso/3.0,iso*simu->thirdinvnion);
                putchar('\n');
                printf("  ---------------------------------------------\n" );
                printf("  total stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "FORMAT_TAU(3)"\n",tau_tot[i][0],tau_tot[i][1],tau_tot[i][2]);
                    iso+=tau_tot[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "FORMAT_ee(1) "("FORMAT_ee(1)")\n",iso/3,iso*simu->thirdinvnion);
                putchar('\n');
            }
            else {
                printf("  ---------------------------------------------\n" );
                printf("  total stress tensor :                \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "FORMAT_TAU(3)"\n",tau_tot[i][0],tau_tot[i][1],tau_tot[i][2]);
                    iso+=tau_tot[i][i];
                }
                printf("  ---------------------------------------------\n" );
                printf("  iso = "FORMAT_ee(1) "("FORMAT_ee(1)")\n",iso/3,iso*simu->thirdinvnion);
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
            fprintf(fp,"%7d"FORMAT_ee(6)"\n",md->istep,time,e_tot,thermo->e_kin,u_tot,u_vdw,thermo->u_coul);
            fprintf(fp,"%7d"FORMAT_ee(6)"\n",md->istep,temp_r,pressure,pvir_vdw,thermo->pvir_coul,simuCell->Omega,h_tot);
            oszcall+=1;
        }
    }
}
