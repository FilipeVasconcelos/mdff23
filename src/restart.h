#ifndef RESTART_H
#define RESTART_H
#include <stdbool.h>
#include "global.h"
#include "config.h"
#include "md.h"
/* RESTART file : same purpose as mdff (lwrite_restart / full_restart)       */
/* text file : step, positions, velocities, thermostat and induced dipoles  */
void write_restart(bool ionode, Global* simu, Ion* ions, MDInfo* md);
void read_restart_state(bool ionode, Global* simu, Ion* ions, MDInfo* md);
void read_restart_dipoles(bool ionode, Global* simu, Ion* ions);
#endif
