#ifndef MATHFF_H
#define MATHFF_H
#include <time.h>
#include <math.h>
#define nint(x) nearbyint(x)
void init_rand(time_t t); 
void expro(double H[3], double * U1, double * U2);
double box_muller(double mean, double sigma);
#endif
