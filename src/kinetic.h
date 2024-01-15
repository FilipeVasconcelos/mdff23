#ifndef KINETIC_H
#define KINETIC_H
#include "md.h"
#include "global.h"
#include "config.h"
void init_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md, Ion* ions, IonType* types);
double calc_temp(size_t nion, double kin);
double calc_kin(size_t nion, Ion* ions); 
void rescale_velocities(bool ionode, bool verbose, Global* simu, MDInfo* md,Ion* ions);
#endif
