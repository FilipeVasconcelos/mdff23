#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <lapacke.h>
#ifdef MPI
#include <mpi.h>
#endif
#include "io.h"
#include "constants.h"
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
        ions[ia].rxs=0.0;ions[ia].rys=0.0;ions[ia].rzs=0.0;
        ions[ia].fxs=0.0;ions[ia].fys=0.0;ions[ia].fzs=0.0;
        ions[ia].massia=0.0;
        ions[ia].invemassia=0.0;
        ions[ia].typia=0;
        ions[ia].qia=0.0;
        for(size_t i=0;i<3;i++){
            ions[ia].atypia[i]=0;
            ions[ia].dipia[i]=0.0;
            ions[ia].muia[i]=0.0;
            ions[ia].efia[i]=0.0;
            for(size_t j=0;j<3;j++){
                ions[ia].quadia[i][j]=0.0;
                ions[ia].polia[i][j]=0.0;
                ions[ia].invepolia[i][j]=0.0;
                ions[ia].efgia[i][j]=0.0;
            }
            for(size_t o=0;o<MAX_EXTRAPOLATE_ORDER;o++){
                ions[ia].dipia_ind[o][i]=0.0;
            }
        }
    }
}

// ****************************************************************************
void update_typeinfo_on_ion(Global* simu, IonType* types, Ion* ions)
{
    size_t ccs,cc;
    cc=0;
    for ( size_t it=0; it <= (simu->ntype-1);it++) {
        types[it].invenionit=1./types[it].nionit;
        ccs = cc;
        cc  = cc + types[it].nionit;
        for ( size_t ia=ccs;ia<=(cc-1);ia++) {
            /***********************************/
            /*        global i                 */
            /***********************************/
            ions[ia].typia      = it;
            ions[ia].massia     = 0.0;
            ions[ia].invemassia = 0.0;
        }
    }
    printf("type information updated on ion\n");
}

// *****************************************************************************
/* label of an ion type : at most 2 characters (atypit, atypia) */
static void read_label(bool ionode, FILE* fp, char label[3], const char* filename) {
    char word[MAX_LEN+1];
    if (fscanf(fp,SCAN_WORD,word)!=1) {
        pErrorVar("reading ion label in %s\n",filename);
        exit(-1);
    }
    if (strlen(word)>2) {
        pErrorVar("ion label '%s' in %s is longer than 2 characters\n",word,filename);
        exit(-1);
    }
    strcpy(label,word);
}

// *****************************************************************************
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType types[]) {

    printlabel(ionode,"Reading header");
    FILE* fp=fopenp(ionode, filename,"r");
    //reading nion
    check_fscanf_fp_zu_var(nion,"reading nion in %s\n",filename);
    //reading configname
    check_fscanf_fp_ss_var(configname,"reading configname in %s\n",filename);
    // reading cell parameters
    for(size_t i=0;i<3;i++){ 
        for(size_t j=0;j<3;j++){ 
            check_fscanf_fp_lf_var(&simuCell->A[i][j],"reading cell in %s\n",filename);
        }
    }
    io_node printf("found cell information on %s\n",filename);
    lattice(simuCell);
    // ------------------
    // type informations
    // ------------------
    //ntype : number of types in POSFF
    check_fscanf_fp_zu_var(ntype,"reading ntype in %s\n",filename);
    if (*ntype>NTYPEMAX) {
        pErrorVar("%zu ion types in %s, at most %d allowed\n",*ntype,filename,NTYPEMAX);
        exit(-1);
    }
    //atypit : types char
    io_node printf("found type information on %s\n",filename);
    for (size_t it=0;it<(*ntype);it++) {
        read_label(ionode,fp,types[it].atypit,filename);
        io_node printf(" %s ",types[it].atypit);
    }
    //nionit : ions per type
    io_node printf("\n");
    for (size_t it=0;it<(*ntype);it++) {
        check_fscanf_fp_zu_var(&types[it].nionit,"reading nionit in %s\n",filename);
        io_node printf(" %zu ",types[it].nionit);
    }
    io_node putchar('\n');
    fclosep(ionode,fp);
}

// ****************************************************************************
void read_config(bool ionode , char* filename, Global* simu,  Cell* simuCell, Ion* ions, IonType* types) {

//    if (simu->lrdf) return; 
    FILE* fp=fopenp(ionode, filename,"r");
    // HEADER is known at this point//
    size_t size_t_;
    double double_;
    char  str_[MAX_LEN+1];
    check_fscanf_fp_zu_var(&size_t_,"reading header (nion) in %s\n",filename);
    check_fscanf_fp_ss_var(    str_,"reading header (configname) in %s\n",filename);
    for (size_t i=0;i<9;i++){ check_fscanf_fp_lf_var(&double_,"reading header (cell) in %s\n",filename); }
    check_fscanf_fp_zu_var(&size_t_,"reading header (ntype) in %s\n",filename);
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_ss_var(str_    ,"reading header (atypit) in %s\n",filename);}
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_zu_var(&size_t_,"reading header (nionit) in %s\n",filename);}

    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    check_fscanf_fp_ss_var(cpos,"reading cpos in %s\n",filename);

    // reading positions of ions
    for (size_t ia=0; ia< simu->nion; ia++ ) {
        // type
        read_label(ionode,fp,ions[ia].atypia,filename);
        //positions
        check_fscanf_fp_lf_var(&ions[ia].rx,"reading %s position of ion [%zu] in %s\n","x",ia,filename);
        check_fscanf_fp_lf_var(&ions[ia].ry,"reading %s position of ion [%zu] in %s\n","y",ia,filename);
        check_fscanf_fp_lf_var(&ions[ia].rz,"reading %s position of ion [%zu] in %s\n","z",ia,filename);
        if (simu->fposff>0) {
            //velocities
            check_fscanf_fp_lf_var(&ions[ia].vx,"reading %s velocity of ion [%zu] in %s\n","x",ia,filename);
            check_fscanf_fp_lf_var(&ions[ia].vy,"reading %s velocity of ion [%zu] in %s\n","y",ia,filename);
            check_fscanf_fp_lf_var(&ions[ia].vz,"reading %s velocity of ion [%zu] in %s\n","z",ia,filename);
        }
        if (simu->fposff>1) {
            //forces
            check_fscanf_fp_lf_var(&ions[ia].fx,"reading %s force of ion [%zu] in %s\n","x",ia,filename);
            check_fscanf_fp_lf_var(&ions[ia].fy,"reading %s force of ion [%zu] in %s\n","y",ia,filename);
            check_fscanf_fp_lf_var(&ions[ia].fz,"reading %s force of ion [%zu] in %s\n","z",ia,filename);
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
    update_typeinfo_on_ion( simu, types, ions);
    sample_config(ionode,simu,ions,types,"just after read_config");
}

// ****************************************************************************
// ****************************************************************************
void printheader(FILE* fp, Global* simu, Cell* simuCell, IonType* types, TypeFile typefile)
{
    if (typefile == 1) { //XDATCAR
        fprintf(fp,"%s \n",simu->configname);
        fprintf(fp,"1.0 \n");
        for(int i=0;i<3;i++){
            for(int j=0;j<3;j++){
                fprintf(fp,FORMAT_FF(1),simuCell->A[i][j]);
            }
            fprintf(fp," \n");
        }
        for(int it=0;it<simu->ntype;it++){
            fprintf(fp,"%s ",types[it].atypit);
        }
        fprintf(fp,"\n");
        for(int it=0;it<simu->ntype;it++){
            fprintf(fp,"%zu ",types[it].nionit);
        }
        fprintf(fp," \n");
    }
    else { // FF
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
    }
}
// ****************************************************************************
/*
256
generated_by_gen_cubic.py
     20.99386800      0.00000000      0.00000000
      0.00000000     20.99386800      0.00000000
      0.00000000      0.00000000     20.99386800
1
A
256
Direct [configuration = step ]
A 0.0 0.0 0.0
...
B 0.5 0.5 0.5
*/
// typefile 0 : TRAJFF
// typefile 1 : XDATCAR 
// ****************************************************************************
void write_config(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions, int ff, size_t step, TypeFile typefile, int coord)
{
    /* only the io node writes : with "a" (TRAJFF) the ranks would mix their lines */
    if (!ionode) return;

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
        if (typefile == XDATCAR) {
            /* XDATCAR (vasp 5) : direct coordinates in [0,1[ */
            xxx[ia] -= floor (xxx[ia]);
            yyy[ia] -= floor (yyy[ia]);
            zzz[ia] -= floor (zzz[ia]);
            continue;
        }
        xxx[ia] -= nint (xxx[ia]);
        yyy[ia] -= nint (yyy[ia]);
        zzz[ia] -= nint (zzz[ia]);
        if ( coord%2 ) dirkar ( &xxx[ia] , &yyy[ia] , &zzz[ia] , simuCell->A ) ;
    }

    FILE * fp=fopenp(ionode,filename,opt);
    /* XDATCAR : header once, before the first configuration written
       (not only at step 0 : the trajectory may start later, see tstart) */
    static bool xdatcar_header = false;
    if ( (! typefile ) || (! xdatcar_header) ) {
        printheader(fp, simu, simuCell, types, typefile);
        if ( typefile == XDATCAR ) xdatcar_header = true;
    }
    if (typefile == XDATCAR) {
        fprintf(fp,"Direct configuration= %zu \n",step+1);
    } else {
        coord%2 ? fprintf(fp,"Cartesian \n") : fprintf(fp,"Direct \n");
    }
    for(int ia=0;ia<simu->nion;ia++){
        if (!typefile) {
            fprintf(fp,"%-3s ",ions[ia].atypia);
        } else {
            fprintf(fp,"  ");
        }

        fprintf(fp,FORMAT_EE(3),xxx[ia],yyy[ia],zzz[ia]);
        if ( ff > 0 && typefile != XDATCAR ) {
            fprintf(fp,FORMAT_EE(3),ions[ia].vx,ions[ia].vy,ions[ia].vz);
        }
        if ( ff > 1 && typefile != XDATCAR ) {
            fprintf(fp,FORMAT_FF(3),ions[ia].fx,ions[ia].fy,ions[ia].fz);
        }
        fprintf(fp,"\n");
    }
    free(xxx);
    free(yyy);
    free(zzz);
    fclosep(ionode,fp);
}

// ****************************************************************************
void write_efall(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions)
{
    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types, 0);
    fprintf(fp,"       ia type              Ex                  Ey                  Ez\n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%8d %2s ",ia+1,ions[ia].atypia);
        for(int i=0;i<3;++i){
            fprintf(fp,FORMAT_EE(1),ions[ia].efia[i]*COUL_UNIT);
        }
        fprintf(fp,"\n");
    }
    fclosep(ionode,fp);
}
// ****************************************************************************
/* electric field gradient at ions (V/A^2 in physical units), same columns as */
/* EFGALL of mdff                                                             */
void write_efgall(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions)
{
    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types, 0);
    fprintf(fp,"       ia type             vxx                 vyy                 vzz                 vxy                 vxz                 vyz\n");
    for(int ia=0;ia<simu->nion;ia++){
        fprintf(fp,"%8d %2s ",ia+1,ions[ia].atypia);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[0][0]*COUL_UNIT);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[1][1]*COUL_UNIT);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[2][2]*COUL_UNIT);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[0][1]*COUL_UNIT);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[0][2]*COUL_UNIT);
        fprintf(fp,FORMAT_EE(1),ions[ia].efgia[1][2]*COUL_UNIT);
        fprintf(fp,"\n");
    }
    fclosep(ionode,fp);
}
// ****************************************************************************
/* principal components of the EFG at ions (NMR), as NMRFF of mdff:          */
/* eigenvalues sorted as |vxx| <= |vyy| <= |vzz|, eta = (vxx - vyy) / vzz     */
/* vasp_sign : sign convention of VASP / GULP (- efg)                         */
void write_nmrff(bool ionode, char* filename, char* opt, Global* simu, IonType* types, Ion* ions, bool vasp_sign)
{
    if (!ionode) return;
    double sgn = vasp_sign ? -1.0 : 1.0;
    FILE * fp=fopen(filename,opt);
    fprintf(fp,"#     ia type              vxx              vyy              vzz              eta\n");
    for(int ia=0;ia<simu->nion;ia++){
        if (types[ions[ia].typia].lwfc < 0) continue; /* Wannier centres (as mdff) */
        double v[9], w[3];
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) v[3*i+j]=sgn*ions[ia].efgia[i][j]*COUL_UNIT;
        if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'N','U',3,v,3,w)!=0) {
            fprintf(stderr,"ERROR: LAPACKE_dsyev failed in write_nmrff\n");
            exit(-1);
        }
        for(int i=0;i<2;i++){ /* sort by increasing absolute value */
            int imin=i;
            for(int j=i+1;j<3;j++) if (fabs(w[j])<fabs(w[imin])) imin=j;
            double t=w[i]; w[i]=w[imin]; w[imin]=t;
        }
        double eta = (w[2]!=0.0) ? (w[0]-w[1])/w[2] : 0.0;
        fprintf(fp,"%8d  %-3s%17.8f%17.8f%17.8f%17.8f\n",ia+1,ions[ia].atypia,w[0],w[1],w[2],eta);
    }
    fclose(fp);
}
// ****************************************************************************
void write_dipff(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions)
{
    FILE * fp=fopenp(ionode,filename,opt);
    printheader(fp, simu, simuCell, types, 0 );
    fprintf(fp,"       ia type              mux                 muy                 muz\n");
    for(size_t ia=0;ia<simu->nion;ia++){
        fprintf(fp,FORMAT_ION,ions[ia].atypia,ia);
        for(size_t i=0;i<3;i++){
            fprintf(fp,FORMAT_EE(1),ions[ia].muia[i]);
        }
        fprintf(fp,"\n");
    }
    fclosep(ionode,fp);
}
// ****************************************************************************
#define DEFAULT_HEAD_SAMPLE_CONFIG 5 
void sample_config(bool ionode, Global* simu,Ion* ions, IonType* types, char* label){
    int n;
    n= (simu->nion <  DEFAULT_HEAD_SAMPLE_CONFIG) ? simu->nion: DEFAULT_HEAD_SAMPLE_CONFIG;
    if ( ionode ) {
        LSEPARATOR;
        printf("   Configuration sample (first %d)   [%s]\n",n,label);
        LSEPARATOR;
        printf("atype  ia              rx              vx              fx\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF(3),ions[ia].atypia,ia,ions[ia].rx,ions[ia].vx,ions[ia].fx);
        }
        printf("atype  ia              ry              vy              fy\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF(3),ions[ia].atypia,ia,ions[ia].ry,ions[ia].vy,ions[ia].fy);
        }
        printf("atype  ia              rz              vz              fz\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF(3),ions[ia].atypia,ia,ions[ia].rz,ions[ia].vz,ions[ia].fz);
        }
        LSEPARATOR;
        putchar('\n');
    }
    double **com;
    com=(double **) malloc((simu->ntype+1)*sizeof(double*));
    for (int i = 0; i < simu->ntype+1; ++i) com[i] = (double*)malloc(3 * sizeof(double));
    printlabel(ionode,"center of mass");
    center_of_mass_pos(simu,ions,com);
    print_com(ionode, types, simu->ntype, com, "positions x mass");
    center_of_mass_vel(simu,ions,com);
    print_com(ionode, types, simu->ntype, com, "velocities");
    center_of_mass_frc(simu,ions,com);
    print_com(ionode, types, simu->ntype, com, "forces");
    for (int i = 0; i < simu->ntype+1; ++i) free(com[i]);
    free(com);

}

/*-----------------------------------------------------------------------------*/
void read_next_traj (bool ionode, FILE *fp, Global* simu, Cell* simuCell, Ion* ions){

    // HEADER is known at this point//
    size_t size_t_;
    char  str_[MAX_LEN+1];
    check_fscanf_fp_zu(&size_t_,"reading header (nion) in TRAJFF\n");
    check_fscanf_fp_ss(str_,"reading header (configname) in TRAJFF\n");
    // the cell of each configuration is read (it changes in NPT trajectories)
    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            check_fscanf_fp_lf(&simuCell->A[i][j],"reading header (cell) in TRAJFF\n");
        }
    }
    lattice(simuCell);
    simu->rhoN=(double)simu->nion * simuCell->inveOmega;
    check_fscanf_fp_zu(&size_t_,"reading header (ntype) in TRAJFF\n");
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_ss(str_,"reading header (atypit) in TRAJFF\n");}
    for (size_t it=0;it<simu->ntype;it++) { check_fscanf_fp_zu(&size_t_,"reading header (nionit) in TRAJFF\n");}

    // Direct or Cartesian
    char cpos[MAX_LEN+1];
    check_fscanf_fp_ss(cpos,"reading cpos in TRAJFF\n");

    // reading positions of ions
    for (size_t ia=0; ia< simu->nion; ia++ ) {
        // type
        read_label(ionode,fp,ions[ia].atypia,"TRAJFF");
        //positions
        check_fscanf_fp_lf_var(&ions[ia].rx,"reading %s position of ion [%zu] in TRAJFF\n","x",ia);
        check_fscanf_fp_lf_var(&ions[ia].ry,"reading %s position of ion [%zu] in TRAJFF\n","y",ia);
        check_fscanf_fp_lf_var(&ions[ia].rz,"reading %s position of ion [%zu] in TRAJFF\n","z",ia);
        if (simu->fposff>0) {
            //velocities
            check_fscanf_fp_lf_var(&ions[ia].vx,"reading %s velocity of ion [%zu] in TRAJFF\n","x",ia);
            check_fscanf_fp_lf_var(&ions[ia].vy,"reading %s velocity of ion [%zu] in TRAJFF\n","y",ia);
            check_fscanf_fp_lf_var(&ions[ia].vz,"reading %s velocity of ion [%zu] in TRAJFF\n","z",ia);
        }
        if (simu->fposff>1) {
            //forces
            check_fscanf_fp_lf_var(&ions[ia].fx,"reading %s force of ion [%zu] in TRAJFF\n","x",ia);
            check_fscanf_fp_lf_var(&ions[ia].fy,"reading %s force of ion [%zu] in TRAJFF\n","y",ia);
            check_fscanf_fp_lf_var(&ions[ia].fz,"reading %s force of ion [%zu] in TRAJFF\n","z",ia);
        }
    }
    // if position are in direct coordinates => cartesian coordinates
    if ((strcmp(cpos,"Direct") == 0 ) || (strcmp(cpos,"D") == 0 )) {
        io_node printf("atomic positions in Direct coordinates -> Cartesian coordinates\n");
        for (size_t ia=0; ia<simu->nion; ia++ ) {
            dirkar(&ions[ia].rx,&ions[ia].ry,&ions[ia].rz, simuCell->A);
        }
    }
    else{
        io_node printf(" atomic positions in Cartesian coordinates\n");
    }
}
//*****************************************************************************
// com[0] type0
// com[1] type1
// com[ntype] alltypes
void center_of_mass_frc(Global* simu, Ion* ions, double** com )
{
#ifdef DEBUG
    printf("inside %s in file : "__FILE__"\n",__func__);
#endif
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=0.0;
        }
    }
    for(size_t ia=0;ia<simu->nion;ia++){
        com[ions[ia].typia][0]+=ions[ia].fx;
        com[ions[ia].typia][1]+=ions[ia].fy;
        com[ions[ia].typia][2]+=ions[ia].fz;
        com[simu->ntype][0]+=ions[ia].fx;
        com[simu->ntype][1]+=ions[ia].fy;
        com[simu->ntype][2]+=ions[ia].fz;
    }
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=com[it][k]/(double)simu->nion;
        }
    }
#ifdef DEBUG
    printf("out of %s in file : "__FILE__"\n",__func__);
#endif
}
//*****************************************************************************
// com[0] type0
// com[1] type1
// com[ntype] alltypes
void center_of_mass_vel(Global* simu, Ion* ions, double** com)
{
#ifdef DEBUG
    printf("inside %s in file : "__FILE__"\n",__func__);
#endif
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=0.0;
        }
    }
    for(size_t ia=0;ia<simu->nion;ia++){
        com[ions[ia].typia][0]+=ions[ia].vx;
        com[ions[ia].typia][1]+=ions[ia].vy;
        com[ions[ia].typia][2]+=ions[ia].vz;
        com[simu->ntype][0]+=ions[ia].vx;
        com[simu->ntype][1]+=ions[ia].vy;
        com[simu->ntype][2]+=ions[ia].vz;
    }
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=com[it][k]/(double)simu->nion;
        }
    }
#ifdef DEBUG
    printf("out of %s in file : "__FILE__"\n",__func__);
#endif
}
//*****************************************************************************
// com[0] type0
// com[1] type1
// com[ntype] alltypes
void center_of_mass_pos(Global* simu, Ion* ions, double** com)
{
#ifdef DEBUG
    printf("inside %s in file : "__FILE__"\n",__func__);
#endif
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=0.0;
        }
    }
    for(size_t ia=0;ia<simu->nion;ia++){
        com[ions[ia].typia][0]+=ions[ia].rx*ions[ia].massia;
        com[ions[ia].typia][1]+=ions[ia].ry*ions[ia].massia;
        com[ions[ia].typia][2]+=ions[ia].rz*ions[ia].massia;
        com[simu->ntype][0]+=ions[ia].rx*ions[ia].massia;
        com[simu->ntype][1]+=ions[ia].ry*ions[ia].massia;
        com[simu->ntype][2]+=ions[ia].rz*ions[ia].massia;
    }
    for(size_t it=0;it<simu->ntype+1;it++){
        for(size_t k=0;k<3;k++){
            com[it][k]=com[it][k]/(double)simu->nion;
        }
    }
#ifdef DEBUG
    printf("out of %s in file : "__FILE__"\n",__func__);
#endif
}

//*****************************************************************************
void print_com(bool ionode, IonType* types, size_t size, double** com, char* label)
{
#ifdef DEBUG
    printf("inside %s in file : "__FILE__"\n",__func__);
#endif
    if (ionode) {
        printf("%s\n",label);
        printf("ALL ");
        for(size_t k=0; k<3;k++) printf(FORMAT_ee(1),com[size][k]);
        putchar('\n');
        for (size_t it=0;it<size;it++){
            printf("%3s ",types[it].atypit);
            for(size_t k=0; k<3;k++) printf(FORMAT_ee(1),com[it][k]);
            putchar('\n');
        }
        putchar('\n');
    }
#ifdef DEBUG
    printf("out of %s in file : "__FILE__"\n",__func__);
#endif
}



