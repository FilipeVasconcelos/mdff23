#ifndef MATHFF_H
#define MATHFF_H
#include "math.h"
#define nint(x) nearbyint(x)
void expro(double H[3], double * U1, double * U2);
double box_muller(double mean, double sigma);
#endif
