#ifndef RUN_MD_H
#define RUN_MD_H
#include "constants.h"
#include "mpiff.h"
void run_md(bool ionode, Cell* simuCell, Global* simu, FieldInfo* field, MDInfo* md, Ion* ions, IonType* types, ThermoInfo* thermo, char* controlfile);
#endif
