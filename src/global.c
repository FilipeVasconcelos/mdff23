#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "global.h"
#include "cell.h"

/******************************************************************************/
Global* init_global(bool ionode, size_t nion, size_t ntype, char* configname, Cell* C, char* filename){
    Global* simu;
    simu=malloc(sizeof(Global));
    simu->nion=nion;
    simu->invnion=1.0/(double)nion;
    simu->thirdinvnion=1.0/(3.*(double)nion);
    simu->ntype=ntype;
    simu->rhoN=(double)simu->nion * C->inveOmega;
    strcpy(simu->configname,configname);
    simu->fposff=0;
    /* gen allowed input strings for integrator */
    strcpy(simu->allwd_fposff[0],"rnn"); /* only positions */
    strcpy(simu->allwd_fposff[1],"rvn"); /* positions + velocities */
    strcpy(simu->allwd_fposff[2],"rvf"); /* positions + velocities + forces */
    simu->skindiff=0.15;
    simu->lstatic=false;
    simu->lverletL=true;
    simu->lpstress=false;
    simu->lrdf=false;
    global_controlf(ionode,filename,simu);
    return simu;
}
// ****************************************************************************
void global_controlf(bool ionode,char* filename,Global* simu){
    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_string(ionode,fp,buffer,"fposff",&simu->fposff, FPOSFF);
        read_bool(ionode,fp,buffer,"lverletL",&simu->lverletL);
        read_bool(ionode,fp,buffer,"lstatic",&simu->lstatic);
        read_bool(ionode,fp,buffer,"lreduced",&simu->lreduced);
        read_bool(ionode,fp,buffer,"lrdf",&simu->lrdf);
        read_bool(ionode,fp,buffer,"lpstress",&simu->lpstress);
        read_double(ionode,fp,buffer,"skindiff",&simu->skindiff);
        read_double(ionode,fp,buffer,"cutshortrange",&simu->cutshortrange);
        read_double(ionode,fp,buffer,"cutlongrange",&simu->cutlongrange);
    }
    fclosep(ionode,fp);
    if (simu->lstatic) simu->lverletL=false;

}

// ****************************************************************************
void info_global(bool ionode, Global* simu){
    if (ionode) {
        SEPARATOR;
        LSEPARATOR;
        printf("configname                      : %s\n",simu->configname);
        printf("number of types  (ntype)        : %zu\n",simu->ntype);
        printf("number of ions   (nion)         : %zu\n",simu->nion);
        printf("number density   (rhoN)         : %lf\n",simu->rhoN);
        putchar('\n');
    }
}

