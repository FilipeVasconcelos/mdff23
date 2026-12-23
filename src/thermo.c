#include <stdio.h>
#include <stdlib.h>
#include "io.h"
#include "global.h"
#include "constants.h"
#include "config.h"
#include "md.h"
#include "cell.h"
#include "field.h"
#include "kinetic.h"
#include "thermo.h"

static size_t oszcall;
/******************************************************************************/
ThermoInfo* init_thermo(){
    ThermoInfo* thermo=malloc(sizeof(ThermoInfo));
    thermo->e_kin=0.0;
    thermo->e_nvt=0.0;
    thermo->u_lj=0.0;
    thermo->u_bmhftd=0.0;
    thermo->u_morse=0.0;
    thermo->u_coul=0.0;
    thermo->u_pol=0.0;
    thermo->pvir_lj=0.0;
    thermo->pvir_bmhftd=0.0;
    thermo->pvir_morse=0.0;
    thermo->pvir_coul=0.0;
    thermo->csvr_conint=0.0;
    for (int i=0;i<3;i++){
        for(int j=i;j<3;j++){
            thermo->tau_lj[i][j]=0.0;
            thermo->tau_lj[j][i]=0.0;
            thermo->tau_bmhftd[i][j]=0.0;
            thermo->tau_bmhftd[j][i]=0.0;
            thermo->tau_morse[i][j]=0.0;
            thermo->tau_morse[j][i]=0.0;
            thermo->tau_coul[i][j]=0.0;
            thermo->tau_coul[j][i]=0.0;
        }
    }
    return thermo;
}

/******************************************************************************/
void info_thermo(bool ionode, int key, int istep, FILE* fp, 
                 Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, ThermoInfo* thermo)
{
    double acell=simuCell->Anorm[0];
    double bcell=simuCell->Anorm[1];
    double ccell=simuCell->Anorm[2];

    double u_lj,u_bmhftd,u_coul,u_pol;
    double e_kin,e_nvt,csvr_conint;
    u_lj=thermo->u_lj;
    // long range (tail) correction of the lennard-jones energy, as in mdff
    if (field->lnmlj) u_lj += field->nmlj->utail;
    /* the Morse potential is a non bonded potential : counted with bmhftd */
    u_bmhftd=thermo->u_bmhftd + thermo->u_morse;
    u_coul=thermo->u_coul;
    u_pol=thermo->u_pol;
    e_kin=thermo->e_kin;
    e_nvt=thermo->e_nvt;
    csvr_conint=thermo->csvr_conint;

    if (simu->lreducedN) {
        u_lj /= (double) simu->nion;
        u_bmhftd /= (double) simu->nion;
        u_coul /= (double) simu->nion;
        u_pol /= (double) simu->nion;
        e_kin /= (double) simu->nion;
        e_nvt /= (double) simu->nion;
        csvr_conint /= (double) simu->nion;
    }

    double u_nb, u_tot, e_tot, h_tot;
    // non bonded
    u_nb          = u_lj + u_bmhftd;
    u_tot = u_nb + u_coul + u_pol;
    e_tot         = u_tot + e_kin;
    h_tot         = e_tot + e_nvt + csvr_conint;

    thermo->u_tot = u_tot;

    double pvir_lj, pvir_bmhftd, pvir_coul;
    pvir_lj     = thermo->pvir_lj;
    pvir_bmhftd = thermo->pvir_bmhftd + thermo->pvir_morse;
    pvir_coul   = thermo->pvir_coul;
    double temp_r    = calc_temp(simu->nion, e_kin); //* (double) simu->nion ;

    if (simu->lreducedN) {
        pvir_lj     /= (double) simu->nion;
        pvir_bmhftd /= (double) simu->nion;
        pvir_coul   /= (double) simu->nion;
        temp_r      *= (double) simu->nion;
    }

    /* long range (tail) correction of the lennard-jones virial (GPa), as in mdff :
       it enters the total pressure, like utail enters u_tot, but not Pvirvdw */
    double ptail = 0.0;
    if (field->lnmlj) ptail = field->nmlj->ptail;

    double pvir_nb, pvir_tot;
    pvir_nb  = pvir_lj + pvir_bmhftd;
    pvir_tot = pvir_nb + pvir_coul + ( simu->lreducedN ? ptail / (double) simu->nion : ptail );
    
    //double temp_r    = calc_temp(simu->nion, e_kin) * (double) simu->nion ;
    /* P = P_vir + N kB T / V  (GPa). The virial pressures stored in thermo
     * are already in GPa (tau * inveOmegaPU) and extensive quantities,
     * so use them before the lreducedN scaling. */
    double pressure  = ( thermo->pvir_lj + thermo->pvir_bmhftd + thermo->pvir_morse + thermo->pvir_coul + ptail )
                     + (double) simu->nion * temp_r * BOLTZ_UNIT * simuCell->inveOmegaPU;
    thermo->pressure = pressure;

    double iso;
    double time = ( (double) istep ) * md->dt / TIME_UNIT;

    double tau_nb[3][3];
    double tau_tot[3][3];
    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            tau_nb[i][j] = thermo->tau_lj[i][j] + thermo->tau_bmhftd[i][j] + thermo->tau_morse[i][j];
            tau_tot[i][j] = tau_nb[i][j] + thermo->tau_coul[i][j];
        }
    }
    if ( key == 0 ) { /* stdout */
        if (ionode) {
            printf("\n");
            printf("  Thermodynamic information                    \n" );
            printf("  ---------------------------------------------\n" );
            printf("  step                  = %9d\n"             ,istep);
            printf("  time                  = "FORMAT_EE(1)"\n"  ,time);
            printf("  Ekin                  = "FORMAT_EE(1)"\n"  ,e_kin);
            printf("  Temp                  = "FORMAT_EE(1)"\n"  ,temp_r);
            printf("  Utot                  = "FORMAT_EE(1)"\n"  ,u_tot);
            printf("  Uvdw                  = "FORMAT_EE(1)"\n"  ,u_nb);
            printf("  Ucoul                 = "FORMAT_EE(1)"\n"  ,u_coul);
            printf("  Upol                  = "FORMAT_EE(1)"\n"  ,u_pol);
            printf("  Pressure              = "FORMAT_EE(1)"\n"  ,pressure);
            printf("  Pvirvdw               = "FORMAT_EE(1)"\n"  ,pvir_nb);
            printf("  Pvircoul              = "FORMAT_EE(1)"\n"  ,pvir_coul);
            printf("  volume                = "FORMAT_EE(1)"\n"  ,simuCell->Omega);
            printf("  a cell                = "FORMAT_EE(1)"\n"  ,acell);
            printf("  b cell                = "FORMAT_EE(1)"\n"  ,bcell);
            printf("  c cell                = "FORMAT_EE(1)"\n"  ,ccell);
            printf("  ---------------------------------------------\n" );
            printf("  Etot                  = "FORMAT_EE(1)"\n"  ,e_tot);
            printf("  Htot                  = "FORMAT_EE(1)"\n"  ,h_tot);
            putchar('\n');
            putchar('\n');
            if ( (field->lnonbonded) && (field->lcoulombic) && (simu->lpstress) ) {
                printf("  ---------------------------------------------\n" );
                printf("  non_bonded stress tensor :                   \n" );
                printf("  ---------------------------------------------\n" );
                iso=0.0;
                for (int i=0;i<3;i++){
                    printf("  "FORMAT_TAU(3)"\n",tau_nb[i][0],tau_nb[i][1],tau_nb[i][2]);
                        iso+=tau_nb[i][i];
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
            /* U_coul column = Coulomb + polarisation (as mdff), so that Utot = U_nb + U_coul */
            fprintf(fp,"%7d"FORMAT_ee(6)"\n",istep,time,e_tot,e_kin,u_tot,u_nb,u_coul+u_pol);
            fprintf(fp,"%7d"FORMAT_ee(6)"\n",istep,temp_r,pressure,pvir_nb,pvir_coul,simuCell->Omega,h_tot);
            oszcall+=1;
        }
    }
}
