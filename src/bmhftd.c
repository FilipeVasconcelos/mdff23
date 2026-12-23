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
#include "control.h"
#include "cell.h"
#include "verlet.h"
#include "mathff.h"
#include "bmhftd.h"
#include "timing.h"

#ifdef DEBUG
    #define DEBUG_BMHFTD
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_BMHFTD
#endif

/******************************************************************************/
/* pair energy u and force factor w = - (dV/dr) / r at distance d             */
/* V = A exp(-B r) - f6 C / r^6 - f8 D / r^8 + D24 / r^24                     */
/* smooth : V_s = ( V(r) - V(rc) ) exp ( - gamma2 / ( r - rc )^2 )  (CHIK)    */
/******************************************************************************/
static inline void bmhftd_pair(const BmhftdInfo* bmhftd, int p1, int p2, double d, double rc,
                               bool smooth, double *u, double *w){
    double f6=1.0,f8=1.0,fdiff6=0.0,fdiff8=0.0;
    double ir2 = 1.0 / ( d * d );
    double erh = bmhftd->Abmhftd[p1][p2] * exp( - bmhftd->Bbmhftd[p1][p2] * d ) ;
    double ir6 = ir2 * ir2 * ir2;
    double ir8 = ir6 * ir2;
    double ir24 = ir8 * ir8 * ir8 * bmhftd->D24bmhft[p1][p2];
    ir6 = ir6 * bmhftd->Cbmhftd[p1][p2];
    ir8 = ir8 * bmhftd->Dbmhftd[p1][p2];
    /* damping TT */
    if (bmhftd->damping) {
        TT_damping_functions(bmhftd->BDbmhftd[p1][p2],1.0 ,d ,&f6 ,&fdiff6, 6);
        TT_damping_functions(bmhftd->BDbmhftd[p1][p2],1.0 ,d ,&f8 ,&fdiff8, 8);
    }
    double ir6d = ir6 * f6;
    double ir8d = ir8 * f8;
    double v    = erh - ir6d - ir8d + ir24;
    /* - dV/dr */
    double mdv  = bmhftd->Bbmhftd[p1][p2] * erh - 6.0 * ir6d / d - 8.0 * ir8d / d
                + ir6 * fdiff6 + ir8 * fdiff8 + 24.0 * ir24 / d;
    if (smooth) {
        double s  = d - rc;
        double s2 = s * s;
        /* the smoothing function underflows next to rc (and 1/s^3 overflows at rc) */
        if ( s2 * 700.0 < bmhftd->gamma2_bmhft ) {
            *u = 0.0;
            *w = 0.0;
            return;
        }
        double g    = exp( - bmhftd->gamma2_bmhft / s2 );
        double dgdr = g * 2.0 * bmhftd->gamma2_bmhft / ( s2 * s );
        v  -= bmhftd->ucut[p1][p2];
        mdv = mdv * g - v * dgdr;
        v  *= g;
    }
    *u = v;
    *w = mdv / d;
}

/******************************************************************************/
void init_bmhftd(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, FieldInfo* field, ThermoInfo* thermo) {

#ifdef DEBUG_BMHFTD
    printf("inside init_bmhftd\n");
#endif
    BmhftdInfo* bmhftd=field->bmhftd;
    default_bmhftd(simu,bmhftd);
    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

/* -------------------------------*/
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double_types(ionode,fp,buffer,simu->ntype,"Abmhftd",bmhftd->Abmhftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Bbmhftd",bmhftd->Bbmhftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Cbmhftd",bmhftd->Cbmhftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"Dbmhftd",bmhftd->Dbmhftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"BDbmhftd",bmhftd->BDbmhftd);
        read_double_types(ionode,fp,buffer,simu->ntype,"D24bmhft",bmhftd->D24bmhft);
        read_bool(ionode,fp,buffer,"lsmooth_bmhft",&bmhftd->lsmooth_bmhft);
        read_double(ionode,fp,buffer,"gamma2_bmhft",&bmhftd->gamma2_bmhft);
    }
    fclosep(ionode,fp);

    for ( int it=0;it<simu->ntype; it++) {
        for ( int jt=0; jt<simu->ntype; jt++) {
            // symmetric pot
            if (jt>=it){
                bmhftd->Abmhftd[jt][it] =bmhftd->Abmhftd[it][jt];
                bmhftd->Bbmhftd[jt][it] =bmhftd->Bbmhftd[it][jt];
                bmhftd->Cbmhftd[jt][it] =bmhftd->Cbmhftd[it][jt];
                bmhftd->Dbmhftd[jt][it] =bmhftd->Dbmhftd[it][jt];
                bmhftd->BDbmhftd[jt][it]=bmhftd->BDbmhftd[it][jt];
                bmhftd->D24bmhft[jt][it]=bmhftd->D24bmhft[it][jt];
            }
        }
    }
    if (field->lbmhftd) {
        get_TT_damp();
        bmhftd->damping=true;
    }
    else {
        bmhftd->damping=false;
    }
    if (bmhftd->lsmooth_bmhft) {
        if (bmhftd->gamma2_bmhft <= 0.0) {
            pError("gamma2_bmhft should be > 0 with lsmooth_bmhft\n");
            exit(-1);
        }
        // V(rc) for the shift
        double wcut;
        for ( int it=0;it<simu->ntype; it++) {
            for ( int jt=0; jt<simu->ntype; jt++) {
                bmhftd_pair(bmhftd,it,jt,simu->cutshortrange,simu->cutshortrange,false,
                            &bmhftd->ucut[it][jt],&wcut);
            }
        }
    }
    info_bmhftd(ionode, simu, bmhftd , types);
}

/******************************************************************************/
void default_bmhftd(Global* simu,BmhftdInfo* bmhftd){
    for ( int it=0;it<simu->ntype; it++){
        for ( int jt=0; jt<simu->ntype; jt++){
            bmhftd->Abmhftd[it][jt]=0.0;
            bmhftd->Bbmhftd[it][jt]=0.0;
            bmhftd->Cbmhftd[it][jt]=0.0;
            bmhftd->Dbmhftd[it][jt]=0.0;
            bmhftd->BDbmhftd[it][jt]=0.0;
            bmhftd->D24bmhft[it][jt]=0.0;
            bmhftd->ucut[it][jt]=0.0;
        }
    }
    bmhftd->lsmooth_bmhft=false;
    bmhftd->gamma2_bmhft=0.05;
}


/******************************************************************************/
void engforce_bmhftd_pbc(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo) {
#ifdef DEBUG_BMHFTD
    printf("debug : inside engforce_bmhftd_pbc\n");
#endif
    BmhftdInfo* bmhftd=field->bmhftd;
    double rxi,ryi,rzi;
    double rxij,ryij,rzij;
    double fxij,fyij,fzij;
    double rijsq;
    double wij;

    int p1,p2;
    double uu =0.0;
    double ttau[3][3];
    int ia,j1,ja,jb,je;
    int n1,n2,n3;
    double d,uij,wfac,sx,sy,sz;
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

    /* minimum image convention when the cut-off is lower than half the smallest
       perpendicular width of the cell, else explicit sum over the periodic images
       without Verlet list (small cells, e.g. CHIK with rc = 6.5 A and 24 atoms) */
    double wmin = fmin(simuCell->w[0],fmin(simuCell->w[1],simuCell->w[2]));
    bool lmultimage = ( simu->cutshortrange > 0.5 * wmin );
    bool lvlist = simu->lverletList && !lmultimage;
    int nimg = lmultimage ? (int) ceil( simu->cutshortrange / wmin + 0.5 ) : 0;

    #pragma omp parallel default(none)\
                         shared(bmhftd,field,ions,simuCell,simu,uu,ttau,sumfx,sumfy,sumfz,lmultimage,lvlist,nimg)\
                         private(ia,j1,jb,je,ja,rxi,ryi,rzi,rxij,ryij,rzij,rijsq,p1,p2,wij,\
                         fxij,fyij,fzij,d,uij,wfac,sx,sy,sz,n1,n2,n3)
    {
        #pragma omp for reduction (+:uu,ttau,sumfx[:simu->nion],sumfy[:simu->nion],sumfz[:simu->nion]) schedule(dynamic,16)
        for(ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
        //for(ia=0;ia<simu->nion;ia++) { //simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
            rxi = ions[ia].rx;
            ryi = ions[ia].ry;
            rzi = ions[ia].rz;
            if (lvlist) {
                jb=field->verlet_nb->point[ia];
                je=field->verlet_nb->point[ia+1];
            }
            else{
                // ja = ia : interaction of an ion with its own images
                jb = lmultimage ? ia : ia+1;
                je = simu->nion;
            }
            for (j1=jb;j1<je;j1++) {
                ja = lvlist ? field->verlet_nb->list[j1] : j1;
                p1 = ions[ia].typia;
                p2 = ions[ja].typia;
                if ( bmhftd->Abmhftd[p1][p2] == 0.0 ) continue;
                rxij = rxi - ions[ja].rx;
                ryij = ryi - ions[ja].ry;
                rzij = rzi - ions[ja].rz;
                sx = rxij - nint(rxij);
                sy = ryij - nint(ryij);
                sz = rzij - nint(rzij);
                // own images : each pair (n,-n) is seen twice -> 1/2 (forces cancel)
                wfac = ( ja == ia ) ? 0.5 : 1.0;
                for (n1=-nimg;n1<=nimg;n1++) {
                for (n2=-nimg;n2<=nimg;n2++) {
                for (n3=-nimg;n3<=nimg;n3++) {
                    if ( (ja == ia) && (n1 == 0) && (n2 == 0) && (n3 == 0) ) continue;
                    rxij = sx + n1;
                    ryij = sy + n2;
                    rzij = sz + n3;
                    dirkar(&rxij,&ryij,&rzij,simuCell->A);
                    rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
                    if ( rijsq >= simu->cutsrsq ) continue;
                    d = sqrt(rijsq);
                    bmhftd_pair(bmhftd,p1,p2,d,simu->cutshortrange,bmhftd->lsmooth_bmhft,&uij,&wij);
                    uu += wfac * uij;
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
                    ttau[0][0] += wfac * rxij*fxij;
                    ttau[0][1] += wfac * (rxij*fyij + ryij*fxij)*0.5;
                    ttau[0][2] += wfac * (rxij*fzij + rzij*fxij)*0.5;
                    ttau[1][1] += wfac * ryij*fyij;
                    ttau[1][2] += wfac * (ryij*fzij + rzij*fyij)*0.5;
                    ttau[2][2] += wfac * rzij*fzij;
                }}}
            }
        }
    }//omp
    ttau[1][0]=ttau[0][1];
    ttau[2][0]=ttau[0][2];
    ttau[2][1]=ttau[1][2];
    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            thermo->tau_bmhftd[i][j]=ttau[i][j]*simuCell->inveOmegaPU;
        }
    }
    /* Potential energy */
    thermo->u_bmhftd=uu;
    /* Pvirial */
    thermo->pvir_bmhftd=0.0;
    for (int i=0;i<3;i++){
        thermo->pvir_bmhftd+=thermo->tau_bmhftd[i][i]/3;
    }
#ifdef MPI
    //statime(8);
    MPI_Allreduce_sumDouble(&thermo->u_bmhftd,1);
    MPI_Allreduce_sumDouble(&thermo->pvir_bmhftd,1);
    for (size_t ia=0; ia < simu->nion; ia++) {
        MPI_Allreduce_sumDouble(&sumfx[ia],1);
        MPI_Allreduce_sumDouble(&sumfy[ia],1);
        MPI_Allreduce_sumDouble(&sumfz[ia],1);
    }
    MPI_Allreduce_sumDouble(thermo->tau_bmhftd[0],3);
    MPI_Allreduce_sumDouble(thermo->tau_bmhftd[1],3);
    MPI_Allreduce_sumDouble(thermo->tau_bmhftd[2],3);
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
    free(sumfx);
    free(sumfy);
    free(sumfz);

}
/******************************************************************************/
void info_bmhftd(bool ionode, Global* simu, BmhftdInfo* bmhftd , IonType* types){
    if (ionode) {
        printlabel(true,"BMHFT field info");
        LSEPARATOR;
        if (bmhftd->damping) {
            printf("Born-Mayer-Huggins-Fumi-Tosi + Tang-Toennies Damping \n");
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
            printf("Born-Mayer-Huggins-Fumi-Tosi \n");
            LSEPARATOR;
            putchar('\n');
            printf("                            C        D  \n");
            printf(" V = A  exp ( - B  r ) -  ----- -  -----\n");
            printf("                           r^6      r^8 \n");
        }

        putchar('\n');
        printf(" + D24 / r^24 (short-range wall, if D24 /= 0)\n");
        if (bmhftd->lsmooth_bmhft) {
            printf(" shifted and smoothed at the cutoff rc :\n");
            printf(" V_s(r) = ( V(r) - V(rc) ) exp ( - gamma2 / (r - rc)^2 )\n");
            printf(" gamma2 = %-8.4f A^2\n",bmhftd->gamma2_bmhft);
        }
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
                    printf("A      = %16.8e\n",bmhftd->Abmhftd[it][jt]);
                    printf("B      = %16.8e\n",bmhftd->Bbmhftd[it][jt]);
                    printf("C      = %16.8e\n",bmhftd->Cbmhftd[it][jt]);
                    printf("D      = %16.8e\n",bmhftd->Dbmhftd[it][jt]);
                    if (bmhftd->damping) printf("BD     = %16.8e\n",bmhftd->BDbmhftd[it][jt]);
                    printf("D24    = %16.8e\n",bmhftd->D24bmhft[it][jt]);
                }
                else if( (jt>it) ){
                    LSEPARATOR;
                    printf(" %s <--> %s  \n",types[it].atypit,types[jt].atypit);
                    LSEPARATOR;
                    printf("A      = %16.8e (%-16.8e)\n",bmhftd->Abmhftd[it][jt],bmhftd->Abmhftd[jt][it]);
                    printf("B      = %16.8e (%-16.8e)\n",bmhftd->Bbmhftd[it][jt],bmhftd->Bbmhftd[jt][it]);
                    printf("C      = %16.8e (%-16.8e)\n",bmhftd->Cbmhftd[it][jt],bmhftd->Cbmhftd[jt][it]);
                    printf("D      = %16.8e (%-16.8e)\n",bmhftd->Dbmhftd[it][jt],bmhftd->Dbmhftd[jt][it]);
                    if (bmhftd->damping) printf("BD     = %16.8e (%-16.8e)\n",bmhftd->BDbmhftd[it][jt],bmhftd->BDbmhftd[jt][it]);
                    printf("D24    = %16.8e (%-16.8e)\n",bmhftd->D24bmhft[it][jt],bmhftd->D24bmhft[jt][it]);
                }
            }
        }
        putchar('\n');
    } /* ionode */
}

