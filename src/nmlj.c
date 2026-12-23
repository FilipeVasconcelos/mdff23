#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "constants.h"
#include "io.h"
#include "control.h"
#include "cell.h"
#include "colors.h"
#include "config.h"
#include "field.h"
#include "thermo.h"
#include "md.h"
#include "global.h"
#include "nmlj.h"
#include "mpiff.h"

#ifdef DEBUG
    #define DEBUG_NMLJ
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_NMLJ
#endif
/******************************************************************************/
double addtruncU(int p1 , int p2, double srp, double srq, NmljInfo* nmlj){
    if (nmlj->trunctype == 0) {
        return nmlj->epsqp[p1][p2] * ( nmlj->plj[p1][p2] * srq - nmlj->qlj[p1][p2] * srp ) ;
    }
    else if (nmlj->trunctype == 1) {
        return nmlj->epsqp[p1][p2] * ( nmlj->plj[p1][p2] * srq - nmlj->qlj[p1][p2] * srp ) - nmlj->uc[p1][p2];
    }
    else {
        return 0.0;
    }
}


/******************************************************************************/
void default_nmlj(Global* simu,NmljInfo* nmlj){
    nmlj->trunctype=0; // no
    //trunclabel 
    for (size_t k=0;k<SIZE_ALLOWED_TRUNCATION;k++){
        strcpy_allwd(k,nmlj->allwd_truncation[k],TRUNCATION);
    }
    for ( int it=0;it<simu->ntype; it++){
        for ( int jt=0; jt<simu->ntype; jt++){
            nmlj->plj[it][jt]=6.0;
            nmlj->qlj[it][jt]=12.0;
            nmlj->sigmalj[it][jt]=1.0;
            nmlj->epslj[it][jt]=1.0;
        }
    }
}


/******************************************************************************/
void init_nmlj(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo) {

    NmljInfo* nmlj=field->nmlj;
    double srcut3,pp,qq,ppqq,ut,pt,epsppqq,srq,srp,sr,sr2,qq3,pp3;
    double one16 = (1.0 / 6.0) ;
    double two16 = pow(2.0,one16);

    default_nmlj(simu,nmlj);

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double_types(ionode,fp,buffer,simu->ntype,"qlj",nmlj->qlj);
        read_double_types(ionode,fp,buffer,simu->ntype,"plj",nmlj->plj);
        read_double_types(ionode,fp,buffer,simu->ntype,"epslj",nmlj->epslj);
        read_double_types(ionode,fp,buffer,simu->ntype,"sigmalj",nmlj->sigmalj);
        read_string(ionode,fp,buffer,"trunc",&nmlj->trunctype, TRUNCATION);
    }
    fclosep(ionode,fp);

/*
 ==================================================================================================
 TAIL ( checked september 2011) :
 be careful two minus are vanishing

     2 pi rc^3 espilon NA NB    /     p         / sigma* \ q           q         / sigma*  \ p  \
    -------------------------- |  ----------   | ------- |    --   ----------   | -------- |    |
         ( q - p )   V          \ ( q - 3 )     \   rc   /          ( p - 3 )    \  rc     /    /

  virial the same with qp in the first term

 ==================================================================================================
*/

/*
 ==================================================================================================
  simple truncation

  trunclabel = 'linear'
  trunctype  = 1


           eps    /    / sigma* \ q         / sigma* \ p  \
  V  =   ------- |  p | ------- |    -  q  | --------|    |   -  c1   with  sigma* = 2^(1/6)*sigma
          q - p   \    \   r    /           \    r   /    /


          eps      /     /  sigma* \ q        /  sigma* \ p  \
  c1 = ---------  |   p |  -------- |    - q |  -------- |   |      with rc = cutshortrange
         q - p     \     \   rc    /          \   rc    /    /

 ==================================================================================================
*/

/*
 ==================================================================================================
  truncation presented in J. Chem. Phys. 135 (2011) , Sengupta, Vasconcelos, Affouard, Sastry

  trunclabel = 'quadratic'
  trunctype  = 2


         eps    /    / sigma* \ q         / sigma* \ p  \
V  =   ------- |  p | ------- |    -  q  | --------|    |   +  c1 r^2  -  c2 with sigma* 2^(1/6)*sigma
        q - p   \    \   r   /            \    r   /    /


 verified on Sage (January 2013)

              eps p  q           /  / sigma* \ q       /  sigma* \ p \
    c1 =  --------------------- |  | --------|    -   | --------- |  |
          2  ( q - p ) * rc^2    \  \   rc   /         \   rc    /   /

   and

           epsilon     /           / sigma* \ q               / sigma* \ p  \
    c2 =  ----------- |  (2p+qp)  | --------|     - (2q+pq)  | --------|   |
          2 ( q - p )  \           \   rc   /                 \   rc   /   /

 ==================================================================================================
 */
    for ( int it=0;it<simu->ntype; it++) {
        for ( int jt=0; jt<simu->ntype; jt++) {
            // symmetric pot
            if (jt>=it){
                nmlj->plj[jt][it]=nmlj->plj[it][jt];
                nmlj->qlj[jt][it]=nmlj->qlj[it][jt];
                nmlj->sigmalj[jt][it]=nmlj->sigmalj[it][jt];
                nmlj->epslj[jt][it]=nmlj->epslj[it][jt];
            }
            srcut3=simu->cutsrsq*simu->cutshortrange;
            pp=nmlj->plj[it][jt];qq=nmlj->qlj[it][jt];
            pp3=pp-3.0; qq3=qq-3.0;

            /* -------------------------------------------------------------- */
            // used in main energy force function
            // eps / q - p
            nmlj->epsqp[it][jt] = nmlj->epslj[it][jt] /(qq - pp);
            // sigma*^2
            nmlj->sigsq[it][jt]= two16 * two16 * nmlj->sigmalj[it][jt] * nmlj->sigmalj[it][jt] ;
            // for the virial
            nmlj->fc[it][jt] =  (pp * qq * nmlj->epsqp [it][jt]) / nmlj->sigsq [it][jt];
            nmlj->ptwo[it][jt]=pp*0.5;
            nmlj->qtwo[it][jt]=qq*0.5;
            /* -------------------------------------------------------------- */

            // local
            // p*q
            epsppqq=nmlj->epsqp[it][jt];
            ppqq = pp * qq;
            sr2=nmlj->sigsq[it][jt]/simu->cutsrsq;
            sr=sqrt(sr2);
            srp=pow(sr,pp);
            srq=pow(sr,qq);
            //trunctype = 1
            nmlj->uc[it][jt]=epsppqq*(pp*srq-qq*srp);
            //trunctype = 2
            nmlj->c1[it][jt]=epsppqq*ppqq/(2.0*simu->cutsrsq) * (srq-srp);
            nmlj->c2[it][jt]=0.5*epsppqq*((2.0*pp+ppqq)*srq-
                                          (2.0*qq+ppqq)*srp);
            // tail energy
            ut=epsppqq*(pp*srq/qq3 - qq*srp/pp3);
            pt=ppqq*epsppqq*(srq/qq3 -srp/pp3);
            ut*=srcut3*TPI;
            pt*=srcut3*TPI;
            if ( ( types[it].nionit != 0) && ( types[jt].nionit != 0) ) {
                nmlj->utail+=ut*types[it].nionit*types[jt].nionit*simuCell->inveOmega;
                nmlj->ptail+=pt*types[it].nionit*types[jt].nionit*simuCell->inveOmega;
            }
        }
    }
    nmlj->pvtail=nmlj->ptail* simuCell->inveOmega / 3.0;
    nmlj->ptail=nmlj->pvtail/PRESS_UNIT; /* /inveOmega in mdff(fortran) */

    info_nmlj(ionode, simu, nmlj , types);
}

/******************************************************************************/
void engforce_nmlj_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) {
#ifdef DEBUG_NMLJ
    printf("inside %s in file : "__FILE__"\n",__func__);
#endif
    NmljInfo* nmlj=field->nmlj;
    double rxi,ryi,rzi;
    double rxij,ryij,rzij;
    double fxij,fyij,fzij;
    double rijsq;
    double wij;
    double sr2,srp,srq;
    double *sumfx;
    double *sumfy;
    double *sumfz;
    sumfx=malloc(simu->nion*sizeof(*sumfx));
    sumfy=malloc(simu->nion*sizeof(*sumfy));
    sumfz=malloc(simu->nion*sizeof(*sumfz));

    int p1,p2;
    double uu =0.0;
    double ttau[3][3];
    size_t ia,j1,ja,jb,je;

    for (int i=0;i<3;i++){
        for(int j=i;j<3;j++){
            ttau[i][j]=0.0;
        }
    }
    /***************************************
            cartesian to direct
     ***************************************/
    for(size_t ia=0; ia < simu->nion; ia++) {
        sumfx[ia]=0.0; sumfy[ia]=0.0; sumfz[ia]=0.0;
        kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    }

    size_t counttest=0;

    #pragma omp parallel default(none) \
                         shared(uu,ttau,simu,field,ions,simuCell,nmlj,thermo,sumfx,sumfy,sumfz)  \
                         private(ia,j1,jb,je,ja,rxi,ryi,rzi,rxij,ryij,rzij,rijsq,p1,p2,sr2,srp,srq,wij,fxij,fyij,fzij,counttest)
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
            else {
                jb = 0;
                je = simu->nion;
            }
            //printf("debug inside nmlj ia %zu %zu %zu %zu verlet %d\n",ia,jb,je,simu->nion,simu->lverletList);
            for (j1=jb;j1<je;j1++) {

                if (simu->lverletList){
                    ja=field->verlet_nb->list[j1];
                }
                else{
                  ja=j1;
                }
              //  printf("debug inside nmlj ja : %zu\n",ja);
                if ( (( ja > ia ) && !simu->lverletList) ||
                     (( ja !=ia ) &&  simu->lverletList) )  {
#ifdef DEBUG_NMLJ
                    counttest+=1;
                    printf("in nmlj main loop %zu %zu %zu %zu\n",ia,ja,jb,je);
#endif
                    rxij = rxi - ions[ja].rx;
                    ryij = ryi - ions[ja].ry;
                    rzij = rzi - ions[ja].rz;
                    pbc(&rxij,&ryij,&rzij,simuCell->A);
                    rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
                    //printf("rijsq %lf %lf %lf %lf\n",rxi,ions[ja].rx,rijsq, simu->cutsrsq);
                    if ( rijsq < simu->cutsrsq ) {
                        p1 = ions[ia].typia;
                        p2 = ions[ja].typia;
                        sr2 = nmlj->sigsq[p1][p2] / rijsq;
                        srp = pow(sr2,nmlj->ptwo[p1][p2]);
                        srq = pow(sr2,nmlj->qtwo[p1][p2]);
                        uu += addtruncU(p1,p2,srp,srq,nmlj);
                        wij = nmlj->fc[p1][p2] * (srq-srp) * sr2;
                        fxij = wij * rxij;
                        fyij = wij * ryij;
                        fzij = wij * rzij;
                        // Pvirial;
                        //pvv += wij * rijsq;
                        // forces
                        sumfx[ia]    +=  fxij;
                        sumfy[ia]    +=  fyij;
                        sumfz[ia]    +=  fzij;
                        sumfx[ja]    += -fxij;
                        sumfy[ja]    += -fyij;
                        sumfz[ja]    += -fzij;
           	         //   ions[ia].fx +=  fxij;
                     //   ions[ia].fy +=  fyij;
                     //   ions[ia].fz +=  fzij;
                     //   ions[ja].fx += -fxij;
                     //   ions[ja].fy += -fyij;
                     //   ions[ja].fz += -fzij;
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
    } //omp
    ttau[1][0]=ttau[0][1];
    ttau[2][0]=ttau[0][2];
    ttau[2][1]=ttau[1][2];
    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            thermo->tau_lj[i][j]=ttau[i][j]*simuCell->inveOmegaPU;
        }
    }
    thermo->u_lj=uu;
    thermo->pvir_lj=0.0;
    for (int i=0;i<3;i++){
        thermo->pvir_lj += thermo->tau_lj[i][i] / 3;
    }
#ifdef MPI
   // statime(8);
    MPI_Allreduce_sumDouble(&thermo->u_lj,1);
    MPI_Allreduce_sumDouble(&thermo->pvir_lj,1);
    MPI_Allreduce_sumDouble(sumfx,simu->nion);
    MPI_Allreduce_sumDouble(sumfy,simu->nion);
    MPI_Allreduce_sumDouble(sumfz,simu->nion);
    MPI_Allreduce_sumDouble(thermo->tau_lj[0],3);
    MPI_Allreduce_sumDouble(thermo->tau_lj[1],3);
    MPI_Allreduce_sumDouble(thermo->tau_lj[2],3);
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
#ifdef DEBUG_NMLJ
    printf("exiting nmlj engforce count pairs %zu %zu\n",counttest,(simu->nion*(simu->nion-1))/2);
#endif
    free(sumfx);
    free(sumfy);
    free(sumfz);

}

/******************************************************************************/
void info_nmlj(bool ionode, Global* simu, NmljInfo* nmlj , IonType* types){

    if (ionode) {
        SEPARATOR;
        printf("nmlj field info\n");
        LSEPARATOR;
        printf("n-m lennard-jones\n");
        LSEPARATOR;
        putchar('\n');
        printf("       eps    /    / sigma* \\ q       / sigma*  \\ p  \\ \n");
        printf(" V = ------- |  p | ------- |    - q | -------- |    |\n");
        printf("      q - p   \\    \\   r    /         \\    r    /    /\n");

        putchar('\n');
        putchar('\n');
        printf("cutoff      = %-6.2f \n",simu->cutshortrange);
        printf("truncation  = %s (%d)\n",nmlj->allwd_truncation[nmlj->trunctype],nmlj->trunctype);
        printf("long range correction (energy)   : "FORMAT_ee(1)"\n",nmlj->utail);
        printf("long range correction (pressure) : "FORMAT_ee(1)"\n",nmlj->ptail);
        printf("long range correction (pvirial)  : "FORMAT_ee(1)"\n",nmlj->pvtail);
        LSEPARATOR;
        printf("pair interactions\n");
        for(int it=0;it<simu->ntype;it++){
            for(int jt=0;jt<simu->ntype;jt++){
                if( (jt>=it) && (jt==it)){
                    LSEPARATOR;
                    printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                    LSEPARATOR;
                    printf("sigma = %16.8e\n",nmlj->sigmalj[it][jt]);
                    printf("eps   = %16.8e\n",nmlj->epslj[it][jt]);
                    printf("q     = %16.8e\n",nmlj->qlj[it][jt]);
                    printf("p     = %16.8e\n",nmlj->plj[it][jt]);
                }
                else if( (jt>it) ){
                    LSEPARATOR;
                    printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                    LSEPARATOR;
                    printf("sigma = %16.8e (%-16.8e)\n",nmlj->sigmalj[it][jt],nmlj->sigmalj[jt][it]);
                    printf("eps   = %16.8e (%-16.8e)\n",nmlj->epslj[it][jt],nmlj->epslj[jt][it]);
                    printf("q     = %16.8e (%-16.8e)\n",nmlj->qlj[it][jt],nmlj->qlj[jt][it]);
                    printf("p     = %16.8e (%-16.8e)\n",nmlj->plj[it][jt],nmlj->plj[jt][it]);
                }
            }
        }
        putchar('\n');
    } /* ionode */
}
