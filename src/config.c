#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif
#include "constants.h"
#include "io.h"
#include "cell.h"
#include "mathff.h"
#include "field.h"
#include "config.h"
#include <signal.h>


// *****************************************************************************
void init_zeros_ions(size_t nion, Ion* ions){
    for (size_t ia=0;ia<nion;ia++) {
        ions[ia].rx=0.0;ions[ia].ry=0.0;ions[ia].rz=0.0;
        ions[ia].vx=0.0;ions[ia].vy=0.0;ions[ia].vz=0.0;
        ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
    }
}


// *****************************************************************************
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType types[]) {

    FILE* fp=fopenp(ionode, filename,"r");
    //reading nion
    io_node printf("found nion    information on POSFF\n");
    fscanf(fp, "%zu", nion) ;
    //reading configname
    io_node printf("found config  information on POSFF\n");
    fscanf(fp, "%s", configname) ;
    // reading cell parameters
    io_node printf("found cell    information on POSFF\n");
    for(size_t i=0;i<3;i++){ 
        for(size_t j=0;j<3;j++){ 
            fscanf(fp, "%lf",&simuCell->A[i][j]);
        }
    }
    lattice(simuCell);
    // ------------------
    // type informations
    // ------------------
    //ntype : number of types in POSFF
    fscanf(fp, "%zu", ntype); 
    //atypit : types char
    io_node printf("found type    information on POSFF\n");
    for (size_t it=0;it<(*ntype);it++) {
        fscanf(fp,"%s",types[it].atypit);
        io_node printf("%s ",types[it].atypit);
    }
    //nionit : ions per type
    io_node printf("\n");
    for (size_t it=0;it<(*ntype);it++) {
        fscanf(fp,"%zu",&types[it].nionit);
        io_node printf("%zu ",types[it].nionit);
    }
    io_node putchar('\n');
    fclosep(ionode,fp);
}

// ****************************************************************************
void read_config(bool ionode , char* filename, Global* simu,  Cell* simuCell, Ion* ions) {

    if (simu->lrdf) return; 
    FILE* fp=fopenp(ionode, filename,"r");
    // HEADER is known at this point//
    size_t size_t_;
    double double_;
    char  str_[MAX_LEN+1];
    fscanf(fp, "%zu", &size_t_) ;
    fscanf(fp, "%s", str_) ;
    for(size_t i=0;i<3;i++){for(size_t j=0;j<3;j++){ fscanf(fp, "%lf",&double_);}}
    fscanf(fp, "%zu", &size_t_); 
    for (size_t it=0;it<simu->ntype;it++) {fscanf(fp,"%s",str_); }
    for (size_t it=0;it<simu->ntype;it++) {fscanf(fp,"%zu",&size_t_); }


    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    fscanf(fp, "%s", cpos);

    // reading positions of ions
    for (size_t ia=0; ia< simu->nion; ia++ ) {
        fscanf(fp,"%s ",ions[ia].atypia);
        fscanf(fp,"%lf %lf %lf ",&ions[ia].rx,&ions[ia].ry,&ions[ia].rz);
        if (simu->fposff>0) {
            fscanf(fp,"%lf %lf %lf ",&ions[ia].vx,&ions[ia].vy,&ions[ia].vz);
        }
        if (simu->fposff>1) {
            fscanf(fp,"%lf %lf %lf ",&ions[ia].fx,&ions[ia].fy,&ions[ia].fz);
        }
    }
    // if position are in direct coordinates => cartesian coordinates
    if ((strcmp(cpos,"Direct") == 0 ) || (strcmp(cpos,"D") == 0 )) {
        io_node printf("\natomic positions in Direct coordinates -> Cartesian coordinates\n");
        for (size_t ia=0; ia<simu->nion; ia++ ) {
            fprintf(stderr,"before dirkar : "ee3,ions[ia].rx,ions[ia].ry,ions[ia].rz);
            fprintf(stderr,"\n");
            dirkar(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz, simuCell->A);
            fprintf(stderr,"after dirkar : "ee3,ions[ia].rx,ions[ia].ry,ions[ia].rz);
            fprintf(stderr,"\n");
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
    
    sample_config(ionode,simu,ions,"just after read_config");

}


void printheader(FILE* fp, Global* simu, Cell* simuCell, IonType* types)
{
    fprintf(fp,"%zu \n",simu->nion);
    fprintf(fp,"%s \n",simu->configname);
    for(int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            fprintf(fp,FF,simuCell->A[i][j]);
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
void write_config(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions, int key)
{

    double *xxx, *yyy, *zzz;
    xxx= malloc(simu->nion*sizeof(*xxx));
    yyy= malloc(simu->nion*sizeof(*yyy));
    zzz= malloc(simu->nion*sizeof(*zzz));
    for(int ia=0;ia<simu->nion;ia++){
        xxx[ia]=ions[ia].rx;yyy[ia]=ions[ia].ry;zzz[ia]=ions[ia].rz;
        /***************************************/
        /*  minimum image convention  */
        /***************************************/
        kardir ( &xxx[ia] , &yyy[ia] , &zzz[ia] , simuCell->B ) ;
        xxx[ia] -= nint (xxx[ia]);
        yyy[ia] -= nint (yyy[ia]);
        zzz[ia] -= nint (zzz[ia]);
        dirkar ( &xxx[ia] , &yyy[ia] , &zzz[ia] , simuCell->A ) ;
    }

    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types);
    fprintf(fp,"Cartesian \n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%s ",ions[ia].atypia);
        fprintf(fp,EE3,xxx[ia],yyy[ia],zzz[ia]);
        if (key>0) fprintf(fp,EE3,ions[ia].vx,ions[ia].vy,ions[ia].vz);
        if (key>1) fprintf(fp,EE3,ions[ia].fx,ions[ia].fy,ions[ia].fz);
        fprintf(fp,"\n");
    }
    free(xxx);
    free(yyy);
    free(zzz);
    fclosep(ionode,fp);
}

void write_efall(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions)
{
    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types);
    fprintf(fp,"       ia type              Ex                  Ey                  Ez\n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%8d %2s ",ia,ions[ia].atypia);
        for(int i=0;i<3;i++){
            fprintf(fp,EE,ions[ia].efia[i]);
        }
        fprintf(fp,"\n");
    }
    fclosep(ionode,fp);
}
void write_dipff(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions)
{
    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types);
    fprintf(fp,"       ia type              mux                 muy                 muz\n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%8d %2s ",ia,ions[ia].atypia);
        for(int i=0;i<3;i++){
            fprintf(fp,EE,ions[ia].muia[i]);
        }
        fprintf(fp,"\n");
    }
    fclosep(ionode,fp);
}
/*-----------------------------------------------------------------------------*/
#define DEFAULT_HEAD_SAMPLE_CONFIG 5 
void sample_config(bool ionode, Global* simu,Ion* ions, char* label){
    int n;
    n= (simu->nion <  DEFAULT_HEAD_SAMPLE_CONFIG) ? simu->nion: DEFAULT_HEAD_SAMPLE_CONFIG;
    if ( ionode ) {
        LSEPARATOR;
        printf("   Configuration sample (first %d)   [%s]\n",n,label);
        LSEPARATOR;
        printf("   ia atype              rx              vx              fx\n");
        for (int ia=0;ia<n;ia++){
            printf("%5d %5s "ee3"\n",ia,ions[ia].atypia,ions[ia].rx,ions[ia].vx,ions[ia].fx);
        }
        printf("   ia atype              ry              vy              fy\n");
        for (int ia=0;ia<n;ia++){
            printf("%5d %5s "ee3"\n",ia,ions[ia].atypia,ions[ia].ry,ions[ia].vy,ions[ia].fy);
        }
        printf("   ia atype              rz              vz              fz\n");
        for (int ia=0;ia<n;ia++){
            printf("%5d %5s "ee3"\n",ia,ions[ia].atypia,ions[ia].rz,ions[ia].vz,ions[ia].fz);
        }
        LSEPARATOR;
        putchar('\n');
    }
}

/*-----------------------------------------------------------------------------*/
void read_next_traj (FILE *fp, Global* simu, Ion* ions){

    // HEADER is known at this point//
    size_t size_t_;
    double double_;
    char  str_[MAX_LEN+1];
    fscanf(fp, "%zu", &size_t_) ;
    fscanf(fp, "%s", str_) ;
    for(size_t i=0;i<3;i++){for(size_t j=0;j<3;j++){ fscanf(fp, "%lf",&double_);}}
    fscanf(fp, "%zu", &size_t_);
    for (size_t it=0;it<simu->ntype;it++) {fscanf(fp,"%s",str_); }
    for (size_t it=0;it<simu->ntype;it++) {fscanf(fp,"%zu",&size_t_); }

    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    fscanf(fp, "%s", cpos);

    // reading positions of ions
    for (size_t ia=0; ia< simu->nion; ia++ ) {
        fscanf(fp,"%s ",ions[ia].atypia);
        fscanf(fp,"%lf %lf %lf ",&ions[ia].rx,&ions[ia].ry,&ions[ia].rz);
        if (simu->fposff>0) {
            fscanf(fp,"%lf %lf %lf ",&ions[ia].vx,&ions[ia].vy,&ions[ia].vz);
        }
        if (simu->fposff>1) {
            fscanf(fp,"%lf %lf %lf ",&ions[ia].fx,&ions[ia].fy,&ions[ia].fz);
        }
    }
}
