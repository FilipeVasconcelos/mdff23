#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "constants.h"
#include "global.h"
#include "field.h"
#include "config.h"
#include "io.h"
#include "control.h"
#include "cell.h"
#include "verlet.h"
#include "mathff.h"
#include "morse.h"

/******************************************************************************/
void init_morse(bool ionode, char* filename, Global* simu, IonType* types, FieldInfo* field) {

    MorseInfo* morse=field->morse;
    for ( int it=0;it<simu->ntype; it++){
        for ( int jt=0; jt<simu->ntype; jt++){
            morse->epsmor[it][jt]=0.0;
            morse->sigmamor[it][jt]=0.0;
            morse->rhomor[it][jt]=0.0;
        }
    }
    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double_types(ionode,fp,buffer,simu->ntype,"epsmor",morse->epsmor);
        read_double_types(ionode,fp,buffer,simu->ntype,"sigmamor",morse->sigmamor);
        read_double_types(ionode,fp,buffer,simu->ntype,"rhomor",morse->rhomor);
    }
    fclosep(ionode,fp);

    // symmetric pot
    for ( int it=0;it<simu->ntype; it++) {
        for ( int jt=it+1; jt<simu->ntype; jt++) {
            morse->epsmor[jt][it]  =morse->epsmor[it][jt];
            morse->sigmamor[jt][it]=morse->sigmamor[it][jt];
            morse->rhomor[jt][it]  =morse->rhomor[it][jt];
        }
    }
    info_morse(ionode, simu, morse, types);
}

/******************************************************************************/
void engforce_morse_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) {

    MorseInfo* morse=field->morse;
    double rxi,ryi,rzi;
    double rxij,ryij,rzij;
    double fxij,fyij,fzij;
    double rijsq,d,e1,wij;
    int p1,p2;
    int ia,j1,ja,jb,je;
    double uu=0.0;
    double ttau[3][3];
    double *sumfx,*sumfy,*sumfz;
    sumfx=malloc(simu->nion*sizeof(*sumfx));
    sumfy=malloc(simu->nion*sizeof(*sumfy));
    sumfz=malloc(simu->nion*sizeof(*sumfz));

    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            ttau[i][j]=0.0;
        }
    }
    for(size_t ia=0; ia < simu->nion; ia++) {
        sumfx[ia]=0.0; sumfy[ia]=0.0; sumfz[ia]=0.0;
        kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    }

    #pragma omp parallel default(none)\
                         shared(morse,field,ions,simuCell,simu,uu,ttau,sumfx,sumfy,sumfz)\
                         private(ia,j1,jb,je,ja,rxi,ryi,rzi,rxij,ryij,rzij,rijsq,p1,p2,wij,\
                         fxij,fyij,fzij,d,e1)
    {
        #pragma omp for reduction (+:uu,ttau,sumfx[:simu->nion],sumfy[:simu->nion],sumfz[:simu->nion]) schedule(dynamic,16)
        for(ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
            rxi = ions[ia].rx;
            ryi = ions[ia].ry;
            rzi = ions[ia].rz;
            if (simu->lverletList) {
                jb=field->verlet_nb->point[ia];
                je=field->verlet_nb->point[ia+1];
            }
            else{
                jb = ia+1;
                je = simu->nion;
            }
            for (j1=jb;j1<je;j1++) {
                ja = simu->lverletList ? field->verlet_nb->list[j1] : j1;
                if ( ja == ia ) continue;
                p1 = ions[ia].typia;
                p2 = ions[ja].typia;
                if ( morse->epsmor[p1][p2] == 0.0 ) continue;
                rxij = rxi - ions[ja].rx;
                ryij = ryi - ions[ja].ry;
                rzij = rzi - ions[ja].rz;
                rxij -= nint(rxij);
                ryij -= nint(ryij);
                rzij -= nint(rzij);
                dirkar(&rxij,&ryij,&rzij,simuCell->A);
                rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
                if ( rijsq >= simu->cutsrsq ) continue;
                d  = sqrt(rijsq);
                /* e1 = exp ( - rho ( r - sigma ) ) */
                e1 = exp( - morse->rhomor[p1][p2] * ( d - morse->sigmamor[p1][p2] ) );
                uu += morse->epsmor[p1][p2] * e1 * ( e1 - 2.0 );
                /* wij = - dV/dr / r */
                wij = 2.0 * morse->epsmor[p1][p2] * morse->rhomor[p1][p2] * e1 * ( e1 - 1.0 ) / d;
                fxij = wij * rxij;
                fyij = wij * ryij;
                fzij = wij * rzij;
                sumfx[ia] +=  fxij;
                sumfy[ia] +=  fyij;
                sumfz[ia] +=  fzij;
                sumfx[ja] += -fxij;
                sumfy[ja] += -fyij;
                sumfz[ja] += -fzij;
                // stress tensor (symmetric)
                ttau[0][0] += rxij*fxij;
                ttau[0][1] += (rxij*fyij + ryij*fxij)*0.5;
                ttau[0][2] += (rxij*fzij + rzij*fxij)*0.5;
                ttau[1][1] += ryij*fyij;
                ttau[1][2] += (ryij*fzij + rzij*fyij)*0.5;
                ttau[2][2] += rzij*fzij;
            }
        }
    }//omp
    ttau[1][0]=ttau[0][1];
    ttau[2][0]=ttau[0][2];
    ttau[2][1]=ttau[1][2];
    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            thermo->tau_morse[i][j]=ttau[i][j]*simuCell->inveOmegaPU;
        }
    }
    thermo->u_morse=uu;
    thermo->pvir_morse=0.0;
    for (int i=0;i<3;i++){
        thermo->pvir_morse+=thermo->tau_morse[i][i]/3;
    }
#ifdef MPI
    MPI_Allreduce_sumDouble(&thermo->u_morse,1);
    MPI_Allreduce_sumDouble(&thermo->pvir_morse,1);
    MPI_Allreduce_sumDouble(sumfx,simu->nion);
    MPI_Allreduce_sumDouble(sumfy,simu->nion);
    MPI_Allreduce_sumDouble(sumfz,simu->nion);
    MPI_Allreduce_sumDouble(thermo->tau_morse[0],3);
    MPI_Allreduce_sumDouble(thermo->tau_morse[1],3);
    MPI_Allreduce_sumDouble(thermo->tau_morse[2],3);
#endif
    for(size_t ia=0; ia < simu->nion; ia++) {
        ions[ia].fx += sumfx[ia]; ions[ia].fy += sumfy[ia]; ions[ia].fz += sumfz[ia];
        dirkar ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->A ) ;
    }
    free(sumfx);
    free(sumfy);
    free(sumfz);
}

/******************************************************************************/
void info_morse(bool ionode, Global* simu, MorseInfo* morse, IonType* types){
    if (ionode) {
        printlabel(true,"Morse field info");
        LSEPARATOR;
        printf(" V = eps [ exp ( -2 rho ( r - sigma ) ) - 2 exp ( - rho ( r - sigma ) ) ]\n");
        printf(" cut at rc without shift\n");
        printf("cutoff      = %-6.2f \n",simu->cutshortrange);
        LSEPARATOR;
        printf("pair interactions\n");
        for(int it=0;it<simu->ntype;it++){
            for(int jt=it;jt<simu->ntype;jt++){
                LSEPARATOR;
                printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                LSEPARATOR;
                printf("eps    = %16.8e\n",morse->epsmor[it][jt]);
                printf("sigma  = %16.8e\n",morse->sigmamor[it][jt]);
                printf("rho    = %16.8e\n",morse->rhomor[it][jt]);
            }
        }
        putchar('\n');
    }
}
