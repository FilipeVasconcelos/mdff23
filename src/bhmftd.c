#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "constants.h"
#include "tt_damp.h"
#include "global.h"
#include "field.h"
#include "config.h"
#include "io.h"
#include "cell.h"
#include "verlet.h"
#include "bhmftd.h"
#include "timing.h"

#ifdef DEBUG
    #define DEBUG_BHMFTD
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_BHMFTD
#endif

/******************************************************************************/
void init_bhmftd(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo) {

#ifdef DEBUG_BHMFTD
    printf("inside init_bhmftd\n");
#endif
    BhmftdInfo* bhmftd=field->bhmftd;
    default_bhmftd(simu,bhmftd);
    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");

/* -------------------------------*/
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double_types(ionode,fp,buffer,simu->ntype,"Abhmftd",bhmftd->Abhmftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Bbhmftd",bhmftd->Bbhmftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Cbhmftd",bhmftd->Cbhmftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Dbhmftd",bhmftd->Dbhmftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"BDbhmftd",bhmftd->BDbhmftd);
    }
    fclosep(ionode,fp);

    for ( int it=0;it<simu->ntype; it++) {
        for ( int jt=0; jt<simu->ntype; jt++) {
            // symmetric pot
            if (jt>=it){
                bhmftd->Abhmftd[jt][it] =bhmftd->Abhmftd[it][jt];
                bhmftd->Bbhmftd[jt][it] =bhmftd->Bbhmftd[it][jt];
                bhmftd->Cbhmftd[jt][it] =bhmftd->Cbhmftd[it][jt];
                bhmftd->Dbhmftd[jt][it] =bhmftd->Dbhmftd[it][jt];
                bhmftd->BDbhmftd[jt][it]=bhmftd->BDbhmftd[it][jt];
            }
        }
    }
    if (field->lbhmftd) {
        get_TT_damp();
        bhmftd->damping=true;
    }
    else {
        bhmftd->damping=false;
    }
    info_bhmftd(ionode, simu, bhmftd , types);
}

/******************************************************************************/
void default_bhmftd(Global* simu,BhmftdInfo* bhmftd){
    for ( int it=0;it<simu->ntype; it++){
        for ( int jt=0; jt<simu->ntype; jt++){
            bhmftd->Abhmftd[it][jt]=0.0;
            bhmftd->Bbhmftd[it][jt]=0.0;
            bhmftd->Cbhmftd[it][jt]=0.0;
            bhmftd->Dbhmftd[it][jt]=0.0;
            bhmftd->BDbhmftd[it][jt]=0.0;
        }
    }
}


/******************************************************************************/
void engforce_bhmftd_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) {
#ifdef DEBUG_BHMFTD
    printf("debug : inside engforce_bhmftd_pbc\n");
#endif
    BhmftdInfo* bhmftd=field->bhmftd;
    double rxi,ryi,rzi;
    double rxij,ryij,rzij;
    double fxij,fyij,fzij;
    double rijsq;
    double wij;

    int p1,p2;
    double uu =0.0;
    double ttau[3][3];
    int ia,j1,ja,jb,je;
    double ir2,d,erh,ir6,ir8,ir6d,ir8d,f6,f8,fdiff6,fdiff8,ir7,ir9;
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

#ifdef DEBUG_BHMFTD
    int counttest=0;
#endif

    #pragma omp parallel default(none)\
                         shared(bhmftd,field,ions,simuCell,simu,uu,ttau,sumfx,sumfy,sumfz)\
                         private(ia,j1,jb,je,ja,rxi,ryi,rzi,rxij,ryij,rzij,rijsq,p1,p2,wij,\
                         fxij,fyij,fzij,ir2,d,erh,ir6,ir8,ir6d,ir8d,f6,f8,fdiff6,fdiff8,ir7,ir9)
    {
        #pragma omp for reduction (+:uu,ttau,sumfx[:simu->nion],sumfy[:simu->nion],sumfz[:simu->nion]) schedule(dynamic,16)
        for(ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
        //for(ia=0;ia<simu->nion;ia++) { //simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
            rxi = ions[ia].rx;
            ryi = ions[ia].ry;
            rzi = ions[ia].rz;
            if (simu->lverletList) {
                jb=field->verlet_nb->point[ia];
                je=field->verlet_nb->point[ia+1];
            }
            else{
                jb = 0;
                je = simu->nion;
            }
            for (j1=jb;j1<je;j1++) {
                if (simu->lverletList){
                    ja=field->verlet_nb->list[j1];
                }
                else{
                    ja=j1;
                }
                if ( (( ja > ia ) && !simu->lverletList) ||
                     (( ja !=ia ) &&  simu->lverletList) )  {
                    p1 = ions[ia].typia;
                    p2 = ions[ja].typia;
                    if ( bhmftd->Abhmftd[p1][p2] == 0.0 ) continue;
                    rxij = rxi - ions[ja].rx;
                    ryij = ryi - ions[ja].ry;
                    rzij = rzi - ions[ja].rz;
                    pbc(&rxij,&ryij,&rzij,simuCell->A);
                    rijsq = rxij * rxij + ryij * ryij + rzij * rzij;

                    if ( rijsq < simu->cutsrsq ) {
                        ir2 = 1.0 / rijsq;
                        d = sqrt(rijsq);
                        erh = bhmftd->Abhmftd[p1][p2] * exp( - bhmftd->Bbhmftd[p1][p2] * d ) ;
                        ir6 = ir2 * ir2 * ir2;
                        ir8 = ir6 * ir2;
                        ir6 = ir6 * bhmftd->Cbhmftd[p1][p2];
                        ir8 = ir8 * bhmftd->Dbhmftd[p1][p2];
                        /* damping TT */
                        if (bhmftd->damping) {
                            TT_damping_functions(bhmftd->BDbhmftd[p1][p2],1.0 ,d ,&f6 ,&fdiff6, 6);
                            TT_damping_functions(bhmftd->BDbhmftd[p1][p2],1.0 ,d ,&f8 ,&fdiff8, 8);
                            ir6d=ir6*f6;
                            ir8d=ir8*f8;
                        }
                        else
                        {
                            fdiff6 = 0.0;
                            fdiff8 = 0.0;
                            ir6d=ir6;
                            ir8d=ir8;
                        }
                        ir7 = 6.0 * ir6d / d;
                        ir9 = 8.0 * ir8d / d;
#ifdef DEBUG_BHMFTD
            counttest+=1;
            io_node printf("in bhmft main loop %d %d %e %e %e %e\n",ia,ja,uu,erh - ir6d - ir8d,sqrt(rijsq),Abhmftd[p1][p2]);
#endif
                        uu += erh - ir6d - ir8d;
                        wij  =  bhmftd->Bbhmftd[p1][p2] * erh - ir7 - ir9 + ir6 * fdiff6 + ir8 * fdiff8;
                        wij  = wij / d;
                        fxij = wij * rxij;
                        fyij = wij * ryij;
                        fzij = wij * rzij;
                        // forces
                        sumfx[ia]    +=  fxij;
                        sumfy[ia]    +=  fyij;
                        sumfz[ia]    +=  fzij;
                        sumfx[ja]    += -fxij;
                        sumfy[ja]    += -fyij;
                        sumfz[ja]    += -fzij;
                        // stress tensor (symmetric!)
                        ttau[0][0] += (rxij*fxij + rxij*fxij)*0.5;
                        ttau[0][1] += (rxij*fyij + ryij*fxij)*0.5;
                        ttau[0][2] += (rxij*fzij + rzij*fxij)*0.5;
                        ttau[1][1] += (ryij*fyij + ryij*fyij)*0.5;
                        ttau[1][2] += (ryij*fzij + rzij*fyij)*0.5;
                        ttau[2][2] += (rzij*fzij + rzij*fzij)*0.5;
                    }
                }
            }
        }
    }//omp
    ttau[1][0]=ttau[0][1];
    ttau[2][0]=ttau[0][2];
    ttau[2][1]=ttau[1][2];
    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            thermo->tau_bhmftd[i][j]=ttau[i][j]*simuCell->inveOmegaPU;
        }
    }
    /* Potential energy */
    thermo->u_bhmftd=uu;
    /* Pvirial */
    thermo->pvir_bhmftd=0.0;
    for (int i=0;i<3;i++){
        thermo->pvir_bhmftd+=thermo->tau_bhmftd[i][i]/3;
    }
#ifdef MPI
    //statime(8);
    MPI_Allreduce_sumDouble(&thermo->u_bhmftd,1);
    MPI_Allreduce_sumDouble(&thermo->pvir_bhmftd,1);
    for (size_t ia=0; ia < simu->nion; ia++) {
        MPI_Allreduce_sumDouble(&sumfx[ia],1);
        MPI_Allreduce_sumDouble(&sumfy[ia],1);
        MPI_Allreduce_sumDouble(&sumfz[ia],1);
    }
    MPI_Allreduce_sumDouble(thermo->tau_bhmftd[0],3);
    MPI_Allreduce_sumDouble(thermo->tau_bhmftd[1],3);
    MPI_Allreduce_sumDouble(thermo->tau_bhmftd[2],3);
    //statime(9);
    //mestime(&COMMCPUtime,9,8);
#endif
    /***************************************
            direct to cartesian
     ***************************************/
    for(size_t ia=0; ia < simu->nion; ia++) {
        ions[ia].fx += sumfx[ia]; ions[ia].fy += sumfy[ia]; ions[ia].fz += sumfz[ia];
        dirkar ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->A ) ;
    }
#ifdef DEBUG_BHMFTD
    io_node printf("exiting bhmft engforce count pairs %d %d\n",counttest,(nion*(nion-1))/2);
#endif
    free(sumfx);
    free(sumfy);
    free(sumfz);

}
/******************************************************************************/
void info_bhmftd(bool ionode, Global* simu, BhmftdInfo* bhmftd , IonType* types){
    if (ionode) {
        printlabel(true,"BHMFT field info");
        LSEPARATOR;
        if (bhmftd->damping) {
            printf("Born-Huggins-Meyer-Fumi-Tossi + Tang-Toennies Damping \n");
            LSEPARATOR;
            putchar('\n');
            printf("                                  C              D  \n");
            printf(" V = A  exp ( - B  r ) - f_6(r) ----- - f_8(r) -----\n");
            printf("                                 r^6            r^8 \n");
            putchar('\n');
            putchar('\n');
            printf("                             n                      \n");
            printf("                            ----   (BD * r)^k       \n");
            printf(" f_n(r) = 1 - exp(-BD r ) * \\     ------------     \n");
            printf("                            /___       k!           \n");
            printf("                             k=0                    \n");
        }
        else
        {
            printf("Born-Huggins-Meyer-Fumi-Tossi \n");
            LSEPARATOR;
            putchar('\n');
            printf("                            C        D  \n");
            printf(" V = A  exp ( - B  r ) -  ----- -  -----\n");
            printf("                           r^6      r^8 \n");
        }

        putchar('\n');
        putchar('\n');
        printf("cutoff      = %-6.2f \n",simu->cutshortrange);
//        printf("truncation  = %s (%d)\n",trunclabel[trunctype],trunctype);
//        printf("long range correction (energy)   : "ee"\n",utail);
//        printf("long range correction (pressure) : "ee"\n",ptail);
        LSEPARATOR;
        printf("pair interactions\n");
        for(int it=0;it<simu->ntype;it++){
            for(int jt=0;jt<simu->ntype;jt++){
                if( (jt>=it) && (jt==it)){
                    LSEPARATOR;
                    printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                    LSEPARATOR;
                    printf("A      = %16.8e\n",bhmftd->Abhmftd[it][jt]);
                    printf("B      = %16.8e\n",bhmftd->Bbhmftd[it][jt]);
                    printf("C      = %16.8e\n",bhmftd->Cbhmftd[it][jt]);
                    printf("D      = %16.8e\n",bhmftd->Dbhmftd[it][jt]);
                    if (bhmftd->damping) printf("BD     = %16.8e\n",bhmftd->BDbhmftd[it][jt]);
                }
                else if( (jt>it) ){
                    LSEPARATOR;
                    printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                    LSEPARATOR;
                    printf("A      = %16.8e (%-16.8e)\n",bhmftd->Abhmftd[it][jt],bhmftd->Abhmftd[jt][it]);
                    printf("B      = %16.8e (%-16.8e)\n",bhmftd->Bbhmftd[it][jt],bhmftd->Bbhmftd[jt][it]);
                    printf("C      = %16.8e (%-16.8e)\n",bhmftd->Cbhmftd[it][jt],bhmftd->Cbhmftd[jt][it]);
                    printf("D      = %16.8e (%-16.8e)\n",bhmftd->Dbhmftd[it][jt],bhmftd->Dbhmftd[jt][it]);
                    if (bhmftd->damping) printf("BD     = %16.8e (%-16.8e)\n",bhmftd->BDbhmftd[it][jt],bhmftd->BDbhmftd[jt][it]);
                }
            }
        }
        putchar('\n');
    } /* ionode */
}

