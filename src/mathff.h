#ifndef MATHFF_H
#define MATHFF_H
#include <time.h>
#include <math.h>
#define nint(x) nearbyint(x)
struct sort
{
    double value;
    int index;
};
double norm(double v[3]);
void mainsort(double *arr, int n , int *index);
double dmin(double a,double b);
double dmin3(double a,double b,double c);
double dmin_arr(double *arr, int n);
int invertmatrix3x3(double A[3][3]);
int pinvsym3x3(double A[3][3]);
void init_rand(unsigned int seed); 
void expro(double H[3], double * U1, double * U2);
double randD();
double box_muller(double mean, double sigma);
double gammadev(int n);
#endif
