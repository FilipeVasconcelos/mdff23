#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "global.h"
#include "cell.h"

/******************************************************************************/
Global init_global(size_t nion, size_t ntype, char* configname, Cell C){
    Global simu;
    simu.nion=nion;
    simu.invnion=1.0/(double)nion;
    simu.thirdinvnion=1.0/(3.*(double)nion);
    simu.ntype=ntype;
    simu.rhoN=(double)simu.nion * C.inveOmega;
    strcpy(simu.configname,configname);
    simu.sFposff=2;
    /* gen allowed input strings for integrator */
    strcpy(simu.allwd_Fposff[0],"rnn"); /* only positions */
    strcpy(simu.allwd_Fposff[1],"rvn"); /* positions + velocities */
    strcpy(simu.allwd_Fposff[2],"rvf"); /* positions + velocities + forces */
    simu.skindiff=0.15;
    simu.lstatic=false;
    simu.lpstress=false;
    simu.lrdf=false;
    simu.lverletL=true;
    return simu;
}

// ****************************************************************************
void info_global(bool ionode, Global simu){
    if (ionode) {
        SEPARATOR;
        LSEPARATOR;
        printf("configname                      : %s\n",simu.configname);
        printf("number of types  (ntype)        : %zu\n",simu.ntype);
        printf("number of ions   (nion)         : %zu\n",simu.nion);
        printf("number density   (rhoN)         : %lf\n",simu.rhoN);
        putchar('\n');
    }
}

