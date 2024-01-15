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
    simu->invnion=((double) 1.0)/((double)nion);
    simu->thirdinvnion=1.0/(3.*(double)nion);
    simu->ntype=ntype;
    simu->rhoN=(double)simu->nion * C->inveOmega;
    strcpy(simu->configname,configname);
    simu->fposff=0;
    simu->ftrajff=0;
    /* gen allowed input strings for integrator */
    for (size_t k=0;k<SIZE_ALLOWED_FORMAT_FF;k++){
        strcpy_allwd(k,simu->allwd_format_ff[k],FORMAT_FF);
    }
    simu->skindiff=0.15;
    simu->lstatic=false;
    simu->lverletL=true;
    simu->lpstress=false;
    simu->lrdf=false;
    simu->lmd=true;
    simu->lreduced=false;
    simu->lreducedN=false;
    global_controlf(ionode,filename,simu);
    simu->cutlrsq=simu->cutlongrange*simu->cutlongrange;
    simu->cutsrsq=simu->cutshortrange*simu->cutshortrange;
    return simu;
}
// ****************************************************************************
void global_controlf(bool ionode,char* filename,Global* simu){
    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_string(ionode,fp,buffer,"fposff",&simu->fposff, FORMAT_FF);
        read_string(ionode,fp,buffer,"ftrajff",&simu->ftrajff, FORMAT_FF);
        read_bool(ionode,fp,buffer,"lverletL",&simu->lverletL);
        read_bool(ionode,fp,buffer,"lstatic",&simu->lstatic);
        read_bool(ionode,fp,buffer,"lreduced",&simu->lreduced);
        read_bool(ionode,fp,buffer,"lreducedN",&simu->lreducedN);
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
        printlabel(true, "Global information");
        if (simu->lrdf) {
            printf("Radial Distribution calculation  lrdf : \n");
        }
        else if ((simu->lstatic) || (simu->lmd))  { 
            printf("configname                      : %s \n",simu->configname);
            printf("number of types  (ntype)        : %zu\n",simu->ntype);
            printf("number of ions   (nion)         : %zu\n",simu->nion);
            printf("number density   (rhoN)         : %lf\n",simu->rhoN);
            printf("format input/output POSFF       : %s \n",simu->allwd_format_ff[simu->fposff]);
            printf("format input/output TRAJFF      : %s \n",simu->allwd_format_ff[simu->ftrajff]);
        }
        putchar('\n');
    }
}

