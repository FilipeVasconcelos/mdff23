#ifndef INTEGRATION_H
#define INTEGRATION_H
void prop_agate(bool ionode, Global* simu,Cell* simuCell,Ion* ions,FieldInfo* field, MDInfo* md,ThermoInfo* thermo);
void prop_velocity_verlet(bool ionode, Global* simu,Cell* simuCel,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
void prop_leap_frog(bool ionode, Global* simu,Cell* simuCel,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
#endif
