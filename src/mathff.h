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
void expro(double h[3], double *u, double *v);
double randD();
double box_muller(double mean, double sigma);
double gamma_random(double a);
#endif
