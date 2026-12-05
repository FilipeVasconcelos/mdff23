#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <lapacke.h>
#include <float.h>
#include "io.h"
#include "constants.h"
#include "mathff.h"
/*******************************************************************************
 EXPRO
 calculates the x-product of two vectors
 adapted from VASP ;)
 ******************************************************************************/
void expro(double H[3], double * U1, double * U2)
{
  H[0]=U1[1]*U2[2]-U1[2]*U2[1];
  H[1]=U1[2]*U2[0]-U1[0]*U2[2];
  H[2]=U1[0]*U2[1]-U1[1]*U2[0];
}

double norm(double v[3])
{
    double norm=0.0;
    for(int i=0;i<3;i++){
        norm+=v[i]*v[i];
    }
    return norm;
}

/******************************************************************************/
double dmin_arr(double *arr, int n){
    double min=DBL_MAX;
    for (int i=0;i<n;i++){
        if ( arr[i]<min ) min=arr[i];
    }
    return min;
}

/******************************************************************************/
double dmin(double a,double b){
    return a<b?a:b;
}
/******************************************************************************/
double dmin3(double a,double b,double c){
    return dmin(dmin(a,b),c);
}
/******************************************************************************/
/* Moore-Penrose pseudo-inverse of a symmetric 3x3 matrix (in place) */
int pinvsym3x3(double A[3][3]){
    double V[9], w[3], emax=0.0;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) V[3*i+j]=0.5*(A[i][j]+A[j][i]);
    if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',3,V,3,w)!=0) return 2;
    for (int k=0;k<3;k++) if (fabs(w[k])>emax) emax=fabs(w[k]);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
        A[i][j]=0.0;
        for (int k=0;k<3;k++) if (fabs(w[k])>1e-12*emax) A[i][j]+=V[3*i+k]*V[3*j+k]/w[k];
    }
    return 0;
}
/******************************************************************************/
int invertmatrix3x3(double A[3][3]){
    int n = 3;
    int nn= n*n;
    int ierr;
    double WORK[9];
    int ipiv[3];

    double S[3][3];
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) S[i][j]=A[i][j];
    dgetrf_(&n,&n,A[0],&n,ipiv,&ierr);
    if (ierr<0) {
        return 1;
    }
    if (ierr>0) {
        /* singular matrix (e.g. polarizability only along x):
           use the pseudo-inverse on the non-zero eigen-subspace */
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) A[i][j]=S[i][j];
        return pinvsym3x3(A);
    }
    dgetri_(&n,A[0],&n,ipiv,WORK,&nn,&ierr);
    if (ierr<0) {
        return 2;
    }
    return 0;

}


/******************************************************************************/
void init_rand(time_t t) {
    srand((unsigned) time(&t));
}

/******************************************************************************/
double randD() {
    return (double) rand()/(double)(RAND_MAX);
}


/******************************************************************************/
double box_muller(double mean, double sigma) {

    double C,U,V,R;
    U=randD();
    V=randD();
    /*while ( (U==0.0) || (V==0.0)) {
        U=randD();
        V=randD();
    }*/
    R = sqrt( -2.0 * log(U));
    C = cos ( 2.0 * PI * V );
    return mean + R * C * sigma;
}

/******************************************************************************/
int cmp(const void *a,const void *b){
    struct sort *a1 = (struct sort *)a;
    struct sort *a2 = (struct sort *)b;
    if ((*a1).value < (*a2).value){
        return -1;
    }
    else if ((*a1).value > (*a2).value){
        return 1;
    }
    else {
        return 0;
    }
}

/******************************************************************************/
void mainsort(double *arr, int n , int *index) {
    struct sort obj[n];
    for (int i=0;i<n;i++){
        obj[i].value = arr[i];
        obj[i].index = i;
    }
    qsort(obj,n,sizeof(obj[0]),cmp);
    for (int i=0;i<n;i++){
        index[i]=obj[i].index;
    }
}

/*
! *********************** SUBROUTINE gammadev **********************************
! adapted from resamplingkin.f90 giovannibussi
! https://sites.google.com/site/giovannibussi/Research/algorithms#TOC-Stochastic-velocity-rescaling
! gamma-distributed random number, implemented as described in numerical recipes
! C version for MDFF23 in January 2024
! ******************************************************************************
*/
double gammadev(int n)
{
    double x,y;
    double v1,v2;
    double am,s,e;
    if (n<1) {
        fprintf(stderr,"bad argument in gammadev\n");
        exit(1);
    }
    if (n<6) {
        x=1.0;
        for(size_t j=0;j<n;j++){
            x*=randD();
        }
        x=-log(x);
    } else {
        do {
            do {
                v1=2.*randD()-1.;
                v2=2.*randD()-1.;
                while ( v1*v1+v2*v2 > 1.0 ) {
                    v1=2.*randD()-1.;
                    v2=2.*randD()-1.;
                }
                y=v2/v1;
                am=(double) n-1.0;
                s=sqrt(2.*am+1.);
                x=s*y+am;
            } while ( x <= 0.0 );
        e=(1.+pow(y,2))*exp(am*log(x/am)-s*y);
        } while (randD() > e ); 
    }
    return x;
}

