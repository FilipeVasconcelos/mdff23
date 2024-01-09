#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif
#include "io.h"
#include "constants.h"
#include "cell.h"
#include "mathff.h"
#include "field.h"
#include "config.h"

// ****************************************************************************
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType types[]) {

    FILE* fp=fopenp(ionode, filename,"r");
    //reading nion
    check_fscanf_fp_zu("reading nion in POSFF\n",nion);
    //reading configname
    check_fscanf_fp_ss("reading configname in POSFF\n",configname);
    // reading cell parameters
    for(size_t i=0;i<3;i++){ 
        for(size_t j=0;j<3;j++){ 
            check_fscanf_fp_lf("reading cell in POSFF\n",&simuCell->A[i][j]);
        }
    }
    lattice(simuCell);
    info_simuCell(ionode, *simuCell);
    // ------------------
    // type informations
    // ------------------
    //ntype : number of types in POSFF
    check_fscanf_fp_zu("reading ntype in POSFF\n",ntype);
    //atypit : types char
    io_node printf("found type information on POSFF\n");
    for (size_t it=0;it<(*ntype);it++) {
        check_fscanf_fp_ss("reading atypit in POSFF\n",types[it].atypit);
        io_node printf(" %s ",types[it].atypit);
    }
    //nionit : ions per type
    io_node printf("\n                               ");
    for (size_t it=0;it<(*ntype);it++) {
        check_fscanf_fp_zu("reading nionit in POSFF\n",&types[it].nionit);
    }
    io_node putchar('\n');
    fclosep(ionode,fp);
}

// ****************************************************************************
void read_config(bool ionode , char* filename, Global* simu,  Cell* simuCell, Ion* ions) {

    FILE* fp=fopenp(ionode, filename,"r");
    // HEADER is known at this point//
    size_t size_t_;
    double double_;
    char  str_[MAX_LEN+1];
    check_fscanf_fp_zu("reading header (nion) in POSFF\n",&size_t_);
    check_fscanf_fp_ss("reading header (configname) in POSFF\n",str_);
    for (size_t i=0;i<9;i++){ check_fscanf_fp_lf("reading header (cell) in POSFF\n",&double_); }
    check_fscanf_fp_zu("reading header (ntype) in POSFF\n",&size_t_);
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_ss("reading header (atypit) in POSFF\n",str_);}
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_zu("reading header (nionit) in POSFF\n",&size_t_);}

    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    check_fscanf_fp_ss("reading cpos in POSFF\n",cpos);

    // reading positions of ions
    for (size_t ia=0; ia< simu->nion; ia++ ) {
        if ( fscanf(fp,"%s ",ions[ia].atypia) == EOF) {
            pErrorVar("reading type of ion [%zu] in POSFF",ia);
        }

        if ( fscanf(fp,"%lf %lf %lf ",&ions[ia].rx,&ions[ia].ry,&ions[ia].rz) == EOF) {
            pErrorVar("reading positions of ion [%zu] in POSFF",ia);
        }
        if (simu->fposff>0) {
            if (fscanf(fp,"%lf %lf %lf ",&ions[ia].vx,&ions[ia].vy,&ions[ia].vz)==EOF) {
                pErrorVar("reading velocities of ion [%zu] in POSFF",ia);
            }
        }
        if (simu->fposff>1) {
            if (fscanf(fp,"%lf %lf %lf ",&ions[ia].fx,&ions[ia].fy,&ions[ia].fz)==EOF) {
                pErrorVar("reading forces of ion [%zu] in POSFF",ia);
            }
        }
    }
    // if position are in direct coordinates => cartesian coordinates
    if ((strcmp(cpos,"Direct") == 0 ) || (strcmp(cpos,"D") == 0 )) {
        io_node printf("\natomic positions in Direct coordinates -> Cartesian coordinates\n");
        for (size_t ia=0; ia<simu->nion; ia++ ) {
            dirkar(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz, simuCell->A);
        }
    }
    else{
        io_node printf("\natomic positions in Cartesian coordinates\n");
    }
    io_node putchar('\n');

    fclosep(ionode,fp);


    for (size_t ia=0; ia< simu->nion; ia++ ) {
        kardir(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz,simuCell->B);
        ions[ia].rx -= nint (ions[ia].rx);
        ions[ia].ry -= nint (ions[ia].ry);
        ions[ia].rz -= nint (ions[ia].rz);
        dirkar(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz,simuCell->A);
    }

}


/*-----------------------------------------------------------------------------*/
/*
256
generated_by_gen_cubic.py
     20.99386800      0.00000000      0.00000000
      0.00000000     20.99386800      0.00000000
      0.00000000      0.00000000     20.99386800
1
A
256
Direct
A 0.0 0.0 0.0
...
B 0.5 0.5 0.5
*/
void write_config(bool ionode, char* filename, char* opt, Cell* simuCell, Global* simu, IonType* types, Ion* ions){

    double *xxx, *yyy, *zzz;
    xxx= malloc(simu->nion*sizeof(*xxx));
    yyy= malloc(simu->nion*sizeof(*yyy));
    zzz= malloc(simu->nion*sizeof(*zzz));
    for(int ia=0;ia<simu->nion;ia++){
        xxx[ia]=ions[ia].rx;yyy[ia]=ions[ia].ry;zzz[ia]=ions[ia].rz;

        /***************************************/
        /*  minimum image convention  */
        /***************************************/
        kardir ( xxx , yyy , zzz , simuCell->B ) ;
        xxx[ia] -= nint (xxx[ia]);
        yyy[ia] -= nint (yyy[ia]);
        zzz[ia] -= nint (zzz[ia]);
        dirkar ( xxx , yyy , zzz , simuCell->A ) ;
    }

    FILE * fp=fopenp(ionode,filename,opt);
    fprintf(fp,"%zu \n",simu->nion);
    fprintf(fp,"%s \n",simu->configname);
    for(int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            fprintf(fp,FORMAT_FF(1),simuCell->A[i][j]);
        }
        fprintf(fp," \n");
    }
    fprintf(fp,"%zu \n",simu->ntype);
    for(int it=0;it<simu->ntype;it++){
        fprintf(fp,"%s ",types[it].atypit);
    }
    fprintf(fp,"\n");
    for(int it=0;it<simu->ntype;it++){
        fprintf(fp,"%zu ",types[it].nionit);
    }
    fprintf(fp," \n");
    fprintf(fp,"Cartesian \n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%s ",ions[ia].atypia);
        fprintf(fp,FORMAT_FF(3),xxx[ia],yyy[ia],zzz[ia]);
        fprintf(fp,FORMAT_FF(3),ions[ia].vx,ions[ia].vy,ions[ia].vz);
        fprintf(fp,FORMAT_FF(3),ions[ia].fx,ions[ia].fy,ions[ia].fz);
        fprintf(fp,"\n");
    }
    fclose(fp);
    free(xxx);
    free(yyy);
    free(zzz);
}

/*-----------------------------------------------------------------------------*/
#define DEFAULT_HEAD_SAMPLE_CONFIG 5 
void sample_config(bool ionode, Global* simu,Ion* ions, char* label){
    int n;
    n= (simu->nion <  DEFAULT_HEAD_SAMPLE_CONFIG) ? simu->nion: DEFAULT_HEAD_SAMPLE_CONFIG;
    if ( ionode ) {
        LSEPARATOR;
        printf("              Configuration sample (first %d)   [%s]\n",n,label);
        LSEPARATOR;
        printf("   ia atype              rx              vx              fx\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF,ions[ia].atypia,ia,ions[ia].rx,ions[ia].vx,ions[ia].fx);
        }
        printf("   ia atype              ry              vy              fy\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF,ions[ia].atypia,ia,ions[ia].ry,ions[ia].vy,ions[ia].fy);
        }
        printf("   ia atype              rz              vz              fz\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF,ions[ia].atypia,ia,ions[ia].rz,ions[ia].vz,ions[ia].fz);
        }
        LSEPARATOR;
        putchar('\n');
    }
}
