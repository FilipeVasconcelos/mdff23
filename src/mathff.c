#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <lapacke.h>
#include <float.h>
#include "io.h"
#include "constants.h"
#include "mathff.h"
/******************************************************************************/
/* cross product h = u x v                                                    */
void expro(double h[3], double *u, double *v)
{
    for (int i=0;i<3;i++){
        int j=(i+1)%3, k=(i+2)%3;
        h[i]=u[j]*v[k]-u[k]*v[j];
    }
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
void init_rand(unsigned int seed) {
    srand(seed);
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
    while ( U==0.0 ) U=randD(); /* avoid log(0) */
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

/******************************************************************************/
/* random number of the gamma distribution (shape a > 0, scale 1)             */
/* G. Marsaglia and W. W. Tsang, ACM Trans. Math. Softw. 26, 363 (2000) :     */
/* with d = a-1/3, c = 1/sqrt(9d), x normal and u uniform, v = (1+cx)^3,      */
/* d*v is accepted when log(u) < x^2/2 + d - d*v + d*log(v).                  */
/* a < 1 : gamma(a) = gamma(a+1) * u^(1/a)                                    */
/******************************************************************************/
double gamma_random(double a)
{
    double boost=1.0;
    if (a<1.0) {
        double u;
        do u=randD(); while (u==0.0);
        boost=pow(u,1.0/a);
        a+=1.0;
    }
    const double d=a-1.0/3.0;
    const double c=1.0/sqrt(9.0*d);
    for (;;) {
        double x=box_muller(0.0,1.0);
        double t=1.0+c*x;
        if (t<=0.0) continue;
        double v=t*t*t;
        double u=randD();
        if (u==0.0 || log(u) < 0.5*x*x + d*(1.0-v+log(v))) return boost*d*v;
    }
}
