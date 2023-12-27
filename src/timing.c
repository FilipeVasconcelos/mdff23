#include <stdio.h>
#include <stdbool.h>
#include "io.h"
#include "timing.h"

/******************************************************************************/
void info_timing(bool ionode){
    if (ionode){
        BLANKLINE;
        LSEPARATOR;
        printf("Timing Info  \n");
        LSEPARATOR;
    }
}
