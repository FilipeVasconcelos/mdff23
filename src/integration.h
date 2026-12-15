#ifndef INTEGRATION_H
#define INTEGRATION_H
void prop_agate(bool ionode, Global* simu,Cell* simuCell,Ion* ions, IonType* types, FieldInfo* field, MDInfo* md,ThermoInfo* thermo);
void prop_velocity_verlet(bool ionode, Global* simu,Cell* simuCel,Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
void prop_leap_frog(bool ionode, Global* simu,Cell* simuCel,Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
void rescale_volume(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
void chain_nhcn ( bool ionode, Global* simu, Ion* ions, MDInfo* md, double *kin , double* vxi , double* xi , double* Q , double L );
#endif
