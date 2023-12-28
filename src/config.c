#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include "constants.h"
#include "io.h"
#include "cell.h"
#include "field.h"
#include "config.h"

//-----------------------------------------------------------------------------
void init_iontype(bool ionode,size_t nion, size_t ntype, IonType* types, Ion* ions, FieldInfo field){

    size_t ccs,cc;
    cc=0;
    for ( size_t it=0; it <= (ntype-1);it++) {
        types[it].invenionit=1./types[it].nionit;
        ccs = cc;
        cc  = cc + types[it].nionit;
        for ( size_t ia=ccs;ia<=(cc-1);ia++) {
            /***********************************/
            /*        global i                 */
            /***********************************/
            ions[ia].typia      = it;
            ions[ia].massia     = types[it].massit;
            ions[ia].invemassia = 1.0/types[it].massit;
            /***********************************/
            /*       coulombic field           */
            /***********************************/
            //if ( field.lcoulombic ) {
            //    ions[ia].qia= types[it].qit;
           // }
        }
    }
    types[ntype].nionit=nion;
    types[ntype].invenionit=1./nion;
}


// ****************************************************************************
void info_config(bool ionode,char* configname, size_t ntype, size_t nion, double rhoN){
    if (ionode) {
        SEPARATOR;
        LSEPARATOR;
        printf("configname                      : %s\n",configname);
        printf("number of types  (ntype)        : %zu\n",ntype);
        printf("number of ions   (nion)         : %zu\n",nion);
        printf("number density   (rhoN)         : %lf\n",rhoN);
        putchar('\n');
    }
}

// ****************************************************************************
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, 
                 char* configname, Cell* simuCell, IonType types[]) {

    FILE* fp=fopenp(ionode, filename,"r");
    //reading nion
    fscanf(fp, "%zu", nion) ;
    //reading configname
    fscanf(fp, "%s", configname) ;
    // reading cell parameters
    for(size_t i=0;i<3;i++){ 
        for(size_t j=0;j<3;j++){ 
            fscanf(fp, "%lf",&simuCell->A[i][j]);
        }
    }
    lattice(simuCell);
    info_simuCell(ionode, *simuCell);
    // ------------------
    // type informations
    // ------------------
    //ntype : number of types in POSFF
    fscanf(fp, "%zu", ntype); 
    //atypit : types char
    io_node printf("found type information on POSFF");
    for (size_t it=0;it<(*ntype);it++) {
        fscanf(fp,"%s",types[it].atypit);
        io_node printf(" %s ",types[it].atypit);
    }
    //nionit : ions per type
    io_node printf("\n                               ");
    for (size_t it=0;it<(*ntype);it++) {
        fscanf(fp,"%zu",&types[it].nionit);
        io_node printf(" %zu ",types[it].nionit);
    }
    io_node putchar('\n');
    fclosep(ionode,fp);
}

// ****************************************************************************
void read_config(bool ionode , char* filename, size_t nion    , size_t ntype,  Cell simuCell, Ion* ions) {

    FILE* fp=fopenp(ionode, filename,"r");
    // HEADER is known at this point//
    size_t size_t_;
    double double_;
    char  str_[MAX_LEN+1];
    fscanf(fp, "%zu", &size_t_) ;
    fscanf(fp, "%s", str_) ;
    for(size_t i=0;i<3;i++){for(size_t j=0;j<3;j++){ fscanf(fp, "%lf",&double_);}}
    fscanf(fp, "%zu", &size_t_); 
    for (size_t it=0;it<ntype;it++) {fscanf(fp,"%s",str_); }
    for (size_t it=0;it<ntype;it++) {fscanf(fp,"%zu",&size_t_); }


    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    fscanf(fp, "%s", cpos);

    // reading positions of ions
    for (size_t ia=0; ia<nion; ia++ ) {
        fscanf(fp,"%s ",ions[ia].atypia);
        fscanf(fp,"%lf %lf %lf ",&ions[ia].rx,&ions[ia].ry,&ions[ia].rz);
        //if (Fposff>0) {
        //    c=fscanf(fp,"%lf %lf %lf ",&vx[ia],&vy[ia],&vz[ia]);
        //}
        //if (Fposff>1) {
        //    c=fscanf(fp,"%lf %lf %lf ",&fx[ia],&fy[ia],&fz[ia]);
        //}
        //printf("ia %d atypia %s"ee9"\n",ia,atypia[ia],rx[ia],ry[ia],rz[ia],vx[ia],vy[ia],vz[ia],fx[ia],fy[ia],fz[ia]);
        printf("ia %zu atypia %s"ee3"\n",ia,ions[ia].atypia,ions[ia].rx,ions[ia].ry,ions[ia].rz);
    }
    // if position are in direct coordinates => cartesian coordinates
    if ((strcmp(cpos,"Direct") == 0 ) || (strcmp(cpos,"D") == 0 )) {
        io_node printf("\natomic positions in Direct coordinates\n");
        for (size_t ia=0; ia<nion; ia++ ) {
            dirkar(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz, simuCell.A);
        }
    }
    else{
        io_node printf("\natomic positions in Cartesian coordinates\n");
    }
    io_node putchar('\n');

    fclosep(ionode,fp);
    //kardir(nion,rx,ry,rz,simuCell.B);
    //replace_pbc(nion,rx,ry,rz);
    //dirkar(nion,rx,ry,rz,simuCell.A);

}
