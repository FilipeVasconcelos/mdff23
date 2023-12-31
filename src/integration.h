#ifndef INTEGRATION_H
#define INTEGRATION_H
void prop_agate(Global* simu,Cell* simuCell,Ion* ions,FieldInfo* field, MDInfo* md,ThermoInfo* thermo);
void prop_velocity_verlet(Global* simu,Cell* simuCel,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
void prop_leap_frog(Global* simu,Cell* simuCel,Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
#endif
