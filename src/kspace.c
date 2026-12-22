#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "field.h"
#include "kspace.h"
#include "cell.h"
#include "config.h"
#include "coulombic.h"
#include "ewald.h"
#include "mathff.h"

//#define DEBUG_STRUCT_FACT

/******************************************************************************/
void init_kspace(Global* simu,Cell* simuCell, Kmesh* km, double alpha, int kES[3]){

    int nk; /* number k points */
    strcpy(km->meshlabel,"kpt-coul");
    for(int k=0;k<3;k++){
        km->kmax[k]=kES[k];
    }
    nk = km->kmax[2] + km->kmax[1] * (2*km->kmax[2]+1) + km->kmax[0] * (2*km->kmax[1]+1) * (2*km->kmax[2]+1);
    km->nk = nk;
    km->kx=malloc(nk*sizeof(*km->kx));
    km->ky=malloc(nk*sizeof(*km->ky));
    km->kz=malloc(nk*sizeof(*km->kz));
    km->kk=malloc(nk*sizeof(*km->kk));
    km->Ak=malloc(nk*sizeof(*km->Ak));
    km->kcoe=malloc(nk*sizeof(*km->kcoe));
    km->rhon_R=malloc(nk*sizeof(*km->rhon_R));
    km->rhon_I=malloc(nk*sizeof(*km->rhon_I));
    km->ckria=malloc(nk*sizeof(**km->ckria));
    km->skria=malloc(nk*sizeof(**km->skria));
    km->str=malloc(nk*sizeof(*km->str));
    for (int ik=0;ik< km->nk;ik++) {
        km->ckria[ik]=malloc(simu->nion*sizeof(*km->ckria));
        km->skria[ik]=malloc(simu->nion*sizeof(*km->skria));
    }
    set_param_kmesh(km,simuCell,alpha);
    reorder_kmesh(km);
}

/******************************************************************************/
void free_kspace(Kmesh* km){
    free(km->kx);
    free(km->ky);
    free(km->kz);
    free(km->kk);
    free(km->Ak);
    free(km->kcoe);
    free(km->rhon_R);
    free(km->rhon_I);
    free(km->str);
    for (int ik=0;ik<km->nk;ik++) {
        free(km->ckria[ik]);
        free(km->skria[ik]);
    }
    free(km->ckria);
    free(km->skria);

}

/******************************************************************************/
void set_param_kmesh(Kmesh *km, Cell* C, double alpha){

    int nk;
    int nymin,nzmin;
    double kk,kx,ky,kz;
    double alpha2=alpha*alpha;
    nk=0;
    for (int nx=0;nx<km->kmax[0]+1;nx++){
        if (nx == 0) {
            nymin = 0;
        }
        else {
            nymin = - km->kmax[1];
        }
        for (int ny = nymin;ny<km->kmax[1]+1;ny++){
            if ( (nx == 0) && (ny == 0)) {
                nzmin = 1;
            }
            else {
                nzmin = - km->kmax[2];
            }
            for (int nz = nzmin;nz<km->kmax[2]+1;nz++){

                kx = TPI * ((double) nx*C->B[0][0] + (double) ny*C->B[1][0] + (double) nz*C->B[2][0]);
                ky = TPI * ((double) nx*C->B[0][1] + (double) ny*C->B[1][1] + (double) nz*C->B[2][1]);
                kz = TPI * ((double) nx*C->B[0][2] + (double) ny*C->B[1][2] + (double) nz*C->B[2][2]);
                kk = kx*kx + ky*ky + kz*kz;
                km->kx[nk]=kx;
                km->ky[nk]=ky;
                km->kz[nk]=kz;
                km->kk[nk]=kk;
                km->Ak[nk]= exp(-kk*0.25/alpha2)/kk;
                km->kcoe[nk]= 2.0 * ( 1.0 / kk + 1.0 / alpha2 / 4.0 );
                nk = nk + 1;
            }
        }
    }
    km->nk=nk; // already known at this point
}


/******************************************************************************/
/* isotropic change of the cell A -> lambda A (npt-nhcnp) : k -> k / lambda   */
/* f = 1/lambda = (V_old/V_new)^(1/3) ; the order of the k-points is kept      */
/******************************************************************************/
void scale_kmesh(Kmesh *km, double alpha, double f){
    double alpha2=alpha*alpha;
    for (int ik=0;ik<km->nk;ik++){
        km->kx[ik] *= f;
        km->ky[ik] *= f;
        km->kz[ik] *= f;
        double kk = km->kk[ik] * f * f;
        km->kk[ik] = kk;
        km->Ak[ik] = exp(-kk*0.25/alpha2)/kk;
        km->kcoe[ik]= 2.0 * ( 1.0 / kk + 1.0 / alpha2 / 4.0 );
    }
}

/******************************************************************************/
void reorder_kmesh(Kmesh *km){

    int *index;
    int is;
    int nk=km->nk; /* number of k-points */
    double *tAk, *tkcoe, *tkx, *tky, *tkz, *tkk;
    tkx=malloc(nk*sizeof(*tkx));
    tky=malloc(nk*sizeof(*tky));
    tkz=malloc(nk*sizeof(*tkz));
    tkk=malloc(nk*sizeof(*tkk));
    tAk=malloc(nk*sizeof(*tAk));
    tkcoe=malloc(nk*sizeof(*tkcoe));

    /* sort index array according to k**2 module */
    index=malloc(nk*sizeof(*index));
    mainsort(km->kk, nk, index);

    /* save before sort */
    for (int ik=0;ik<nk;ik++){
        tkx[ik]=km->kx[ik];
        tky[ik]=km->ky[ik];
        tkz[ik]=km->kz[ik];
        tkk[ik]=km->kk[ik];
        tAk[ik]=km->Ak[ik];
        tkcoe[ik]=km->kcoe[ik];
    }
    /* using sorted index */
    for (int ik=0;ik<nk;ik++){
        is=index[ik];
        km->kx[ik]=tkx[is];
        km->ky[ik]=tky[is];
        km->kz[ik]=tkz[is];
        km->kk[ik]=tkk[is];
        km->Ak[ik]=tAk[is];
        km->kcoe[ik]=tkcoe[is];
    }
    free(index);
    free(tkx);
    free(tky);
    free(tkz);
    free(tkk);
    free(tAk);
    free(tkcoe);
}


/******************************************************************************/
void struct_fact(size_t nion, Ion* ions, Kmesh* km){

#ifdef DEBUG_STRUCT_FACT
    printf("inside struct_fact\n");
#endif
    double kx,ky,kz;
    double rxi,ryi,rzi;
    double k_dot_r;

    int ik,ia;

    for (ik=km->kptDec->iaStart;ik<km->kptDec->iaEnd;ik++){
        if (km->kk[ik] == 0.0) continue;
        kx   = km->kx[ik];
        ky   = km->ky[ik];
        kz   = km->kz[ik];
        for (ia=0;ia<nion;ia++){
            rxi = ions[ia].rx;
            ryi = ions[ia].ry;
            rzi = ions[ia].rz;
            k_dot_r  = ( kx * rxi + ky * ryi + kz * rzi );
            km->ckria[ik][ia]=cos(k_dot_r);
            km->skria[ik][ia]=sin(k_dot_r);
        } /* ia */ 
    } /* kpoint sum */
}
/******************************************************************************/
void charge_density_q(Kmesh* km, Ion* ions, size_t nion, int ik){
    double rhonk_R,rhonk_I;
    double qi;
    rhonk_R = 0.0;
    rhonk_I = 0.0;
    for (int ia=0;ia<nion;ia++){
        qi=ions[ia].qia;
        rhonk_R += qi * km->ckria[ik][ia];
        rhonk_I += qi * km->skria[ik][ia];
    }
    km->rhon_R[ik] += rhonk_R;
    km->rhon_I[ik] += rhonk_I;
}

/******************************************************************************/
void charge_density_mu(Kmesh* km, Ion* ions, size_t nion, int ik){
    double kx,ky,kz;
    double k_dot_mu;
    double rhonk_R,rhonk_I;
    kx   = km->kx[ik];
    ky   = km->ky[ik];
    kz   = km->kz[ik];
    rhonk_R = 0.0;
    rhonk_I = 0.0;
    for (int ia=0;ia<nion;ia++){
        k_dot_mu = ( ions[ia].muia[0] * kx + ions[ia].muia[1] * ky + ions[ia].muia[2] * kz );
        rhonk_R += -k_dot_mu * km->skria[ik][ia];
        rhonk_I +=  k_dot_mu * km->ckria[ik][ia];
    }
    km->rhon_R[ik] += rhonk_R;
    km->rhon_I[ik] += rhonk_I;
}

/******************************************************************************/
void charge_density_qmu(Kmesh* km, Ion* ions, size_t nion, int ik){
    double kx,ky,kz;
    double rhonk_R,rhonk_I;
    double qi;
    double k_dot_mu;
    kx   = km->kx[ik];
    ky   = km->ky[ik];
    kz   = km->kz[ik];
    rhonk_R = 0.0;
    rhonk_I = 0.0;
    for (int ia=0;ia<nion;ia++){
        qi=ions[ia].qia;
        rhonk_R += qi * km->ckria[ik][ia];
        rhonk_I += qi * km->skria[ik][ia];
        k_dot_mu = ( ions[ia].muia[0] * kx + ions[ia].muia[1] * ky + ions[ia].muia[2] * kz );
        rhonk_R += -k_dot_mu * km->skria[ik][ia];
        rhonk_I +=  k_dot_mu * km->ckria[ik][ia];
    }
    km->rhon_R[ik] += rhonk_R;
    km->rhon_I[ik] += rhonk_I;
}
/******************************************************************************/
void struct_fact_rhon(Kmesh* km,  Ion* ions, size_t nion, int ik, bool lqch, bool ldip, double *rhonk_R,double *rhonk_I){

#ifdef DEBUG_STRUCT_FACT
    printf("inside struct_fact_rhon\n");
#endif
    double kx,ky,kz;
    double k_dot_mu;
    double qi;
    double ckria,skria;

    *rhonk_R=0.0;
    *rhonk_I=0.0;
    kx=km->kx[ik];
    ky=km->ky[ik];
    kz=km->kz[ik];
    double * restrict ck = km->ckria[ik];
    double * restrict sk = km->skria[ik];
    /* k.r stored first in sk, then cos/sin in a contiguous loop without
       dependencies : vectorized by the compiler (libmvec), ~3x faster    */
    for (size_t ia=0;ia<nion;ia++) sk[ia] = kx * ions[ia].rx + ky * ions[ia].ry + kz * ions[ia].rz;
    #pragma omp simd
    for (size_t ia=0;ia<nion;ia++){ ck[ia]=cos(sk[ia]); sk[ia]=sin(sk[ia]); }
    double rR=0.0, rI=0.0;
    for (size_t ia=0;ia<nion;ia++){
        ckria=ck[ia]; skria=sk[ia];
        if ( lqch ) {
            qi  = ions[ia].qia;
            rR  += qi * ckria;
            rI  += qi * skria;
        }
        if ( ldip ) {
            k_dot_mu = ( ions[ia].muia[0] * kx + ions[ia].muia[1] * ky + ions[ia].muia[2] * kz );
            rR += -k_dot_mu * skria;
            rI +=  k_dot_mu * ckria;
        }
    }
    *rhonk_R=rR; *rhonk_I=rI;
    km->rhon_R[ik]=*rhonk_R;
    km->rhon_I[ik]=*rhonk_I;
}
