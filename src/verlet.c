#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "config.h"
#include "field.h"
#include "io.h"
#include "md.h"
#include "cell.h"
#include "global.h"
#include "verlet.h"
#ifdef DEBUG
    #define DEBUG_VERLET_NB
    #define DEBUG_VERLET_COUL
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_VERLET_NB
//    #define DEBUG_VERLET_COUL
#endif

/*******************************************************************************/
VerletL* init_verletlist(bool ionode, Global* simu, char* label, double cut){

    if ( ionode ) printf("allocate Verlet List %s\n",label);
    VerletL* vlist=malloc(sizeof(*vlist));
    vlist->list=malloc(simu->nion*VNLMAX*sizeof(*(vlist->list)));
    vlist->point=malloc((simu->nion+1)*sizeof(*(vlist->point)));
    vlist->label=label;
    vlist->cut=cut;
    for(int k=0;k<simu->nion*VNLMAX;k++){
        vlist->list[k]=0;
    }
    // not the best place to do that
    vlist->xvl= malloc(simu->nion*sizeof(*(vlist->xvl)));
    vlist->yvl= malloc(simu->nion*sizeof(*(vlist->yvl)));
    vlist->zvl= malloc(simu->nion*sizeof(*(vlist->zvl)));
    vlist->updatevl = 0;
    return vlist;
}
/*******************************************************************************/
void free_verletlist(VerletL* vlist){
    free(vlist->list);
    free(vlist->point);
    free(vlist->xvl);
    free(vlist->yvl);
    free(vlist->zvl);
    free(vlist);
}
/*******************************************************************************/
void gen_pbc_verletlist(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field){

    double rxi,ryi,rzi;
    double rxij,ryij,rzij;
    double rijsq;
    bool lnonbonded= field->lnonbonded;
    bool lcoulombic= field->lcoulombic;
    VerletL* verlet_nb=field->verlet_nb;
    double rskinsq_nb=verlet_nb->cut*verlet_nb->cut;
    int icount_nb,k_nb;
    VerletL* verlet_coul=field->verlet_coul;
    double rskinsq_coul=verlet_coul->cut*verlet_coul->cut;
    int icount_coul,k_coul;

    for(int k=0;k<simu->nion*VNLMAX;k++){
        if (lnonbonded) verlet_nb->list[k]=0;
        if (lcoulombic) verlet_coul->list[k]=0;
    }
    for(int k=0;k<simu->nion;k++) {
        if (lnonbonded) verlet_nb->point[k]=0;
        if (lcoulombic) verlet_coul->point[k]=0;
    }
    /***************************************
            cartesian to direct
     ***************************************/
    //for(size_t ia=0; ia < simu->nion; ia++) {
    //    kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    //}

    icount_nb=0;
    icount_coul=0;
    for(size_t ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
        rxi = ions[ia].rx;
        ryi = ions[ia].ry;
        rzi = ions[ia].rz;
        k_nb=0;
        k_coul=0;
        for(size_t ja=0;ja<simu->nion;ja++){
            if( ((ia>ja) && ((ia+ja)%2==0)) ||
                ((ia<ja) && ((ia+ja)%2!=0)) ) {
                rxij = rxi - ions[ja].rx;
                ryij = ryi - ions[ja].ry;
                rzij = rzi - ions[ja].rz;
                pbc(&rxij,&ryij,&rzij,simuCell->B);
                rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
                // non bonded sphere
                if ( (lnonbonded) && (rijsq<=rskinsq_nb) ) {
                    verlet_nb->list[icount_nb]=ja;
                    icount_nb+=1;
                    k_nb+=1;
                    if ( (icount_nb < 0) || (icount_nb>=VNLMAX*simu->nion)) {
                        pError("out of bound in gen_verletlist\n");
                    }
                }
                // coulomb sphere
                if ( (lcoulombic) && (rijsq<=rskinsq_coul) ) {
                    verlet_coul->list[icount_coul]=ja;
                    icount_coul+=1;
                    k_coul+=1;
                    if ( (icount_coul < 0) || (icount_coul>=VNLMAX*simu->nion)) {
                        pError("out of bound in gen_verletlist\n");
                    }
                }
            }
        }
        if (lnonbonded) verlet_nb->point[ia]=icount_nb-k_nb;
        if (lcoulombic) verlet_coul->point[ia]=icount_coul-k_coul;
    }
    if (lnonbonded) verlet_nb->point[simu->atomDec->iaEnd]=icount_nb;
    if (lcoulombic) verlet_coul->point[simu->atomDec->iaEnd]=icount_coul;
#ifdef DEBUG_VERLET_NB
    for(size_t ia=0;ia<simu->nion;ia++) {
        printf("ia : %zu nombre de ion dans la sphere NB : %d\n",ia,verlet_nb->point[ia+1]-verlet_nb->point[ia]);
        printf("index start : %d end: %d\n",verlet_nb->point[ia],verlet_nb->point[ia+1]-1);
        printf("list NB   : ");
        for (size_t ja=verlet_nb->point[ia];ja<verlet_nb->point[ia+1];ja++){
        printf("%4d ",verlet_nb->list[ja]);
        }
        putchar('\n');
    }
#endif
#ifdef DEBUG_VERLET_COUL
    for(int k=0;k<simu->nion;k++) {printf("verlet list  COUL%d %d\n",k,verlet_coul->list[k]); }
    for(int k=0;k<simu->nion;k++) {printf("verlet point COUL%d %d\n",k,verlet_coul->point[k]); }
#endif
    /***************************************
              direct to kar
    ***************************************/
    //for(size_t ia=0;ia<simu->nion;ia++) {
    //    dirkar ( &ions[ia].rx, &ions[ia].ry, &ions[ia].rx, simuCell->A ) ;
    //}
}
/*******************************************************************************/
void check_verletlist(bool ionode, Global* simu, Cell* simuCell, Ion* ions, VerletL* vlist, FieldInfo* field, MDInfo* md){

    //printf("debug : inside check_verletlist\n");
    double drneimax=0.0,drneimax2=0.0,drnei;
    double rxvl,ryvl,rzvl;

//    statime(10);
    for(size_t ia=0;ia<simu->nion;ia++){
        rxvl=ions[ia].rx-vlist->xvl[ia];
        ryvl=ions[ia].ry-vlist->yvl[ia];
        rzvl=ions[ia].rz-vlist->zvl[ia];
        pbc(&rxvl,&ryvl,&rzvl,simuCell->A);
        drnei=sqrt(rxvl*rxvl+ryvl*ryvl+rzvl*rzvl);
        if ( drnei > drneimax ) {
            drneimax2=drneimax;
            drneimax=drnei;
        }
        else if ( drnei > drneimax2) {
                drneimax2=drnei;
        }
    }
    if ( drneimax + drneimax2 > simu->skindiff )
    {
        vlist->updatevl+=1;
        gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        // save coordinates
        for (int ia=0;ia<simu->nion;ia++){
            vlist->xvl[ia]=ions[ia].rx;
            vlist->yvl[ia]=ions[ia].ry;
            vlist->zvl[ia]=ions[ia].rz;
        }
    }
    if (vlist->updatevl>1){
        io_pnode printf("  update verlet list : %zu/%d T = %f\n",
                           vlist->updatevl,md->istep,((double)md->istep/vlist->updatevl));
    }
//    statime(11);
//    mestime(&verletLCPUtime,11,10);

}
