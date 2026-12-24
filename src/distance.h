#ifndef DISTANCE_H
#define DISTANCE_H
#include <stdbool.h>
#include "global.h"
#include "cell.h"
#include "config.h"
void distance_tab(bool ionode, Global* simu, Cell* simuCell, Ion* ions);
#endif
