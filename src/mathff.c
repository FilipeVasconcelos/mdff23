#include <time.h>
#include <math.h>
#include <stdlib.h>
#include "constants.h"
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
    while ( (U==0.0) || (V==0.0)) {
        U=randD();
        V=randD();
    }
    R = sqrt( -2.0 * log(U));
    C = cos ( 2.0 * PI * V );
    return mean + R * C * sigma;
}
