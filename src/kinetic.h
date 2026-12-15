#ifndef KINETIC_H
#define KINETIC_H
#include "md.h"
#include "global.h"
#include "config.h"
#include "thermo.h"
void init_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo);
double calc_temp(size_t nion, double kin);
double calc_kin(size_t nion, Ion* ions); 
void rescale_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md, Ion* ions, ThermoInfo* thermo);
double sumnoises(int n);
void andersen_velocities(Global* simu, MDInfo* md, Ion* ions);
double resamplekin(double kk, double sigma, int ndeg, double taut);
#endif
