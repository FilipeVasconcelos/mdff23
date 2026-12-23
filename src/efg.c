#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <lapacke.h>
#include "control.h"
#include "constants.h"
#include "io.h"
#include "field.h"
#include "kspace.h"
#include "verlet.h"
#include "efg.h"
/******************************************************************************/
/* lefg : electric field gradient of the configurations of TRAJFF            */
/* (as calc = 'efg' of mdff, efg.f90)                                        */
/*  - EFGALL  : EFG tensor at each ion (vxx vyy vzz vxy vxz vyz, V/A^2), one  */
/*              block per configuration                                       */
/*  - NMRFF   : principal components |vxx| <= |vyy| <= |vzz| and asymmetry    */
/*              eta = (vxx - vyy) / vzz, one block per configuration          */
/*  - DTVZZFF, DTETAFF, DTIBUFF : distributions of vzz, eta and of the five   */
/*              U_i of Czjzek et al. PRB 23, 2513 (1981), per type (lefg_stat)*/
/* lefg_restart : the EFG are read in EFGALL (written by a previous lefg run) */
/******************************************************************************/
void init_efg(bool ionode, char* filename, EfgInfo* efg)
{
    efg->ncefg=1;
    efg->lefg_restart=false;
    efg->lefg_stat=false;
    efg->vzzmin=-4.0;
    efg->umin=-2.0;
    efg->reseta=0.01;
    efg->resvzz=0.01;
    efg->resu=0.01;
    efg->dvzz=NULL;
    efg->deta=NULL;
    efg->du=NULL;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_int   (ionode,fp,buffer,"ncefg",&efg->ncefg);
        read_bool  (ionode,fp,buffer,"lefg_restart",&efg->lefg_restart);
        read_bool  (ionode,fp,buffer,"lefg_stat",&efg->lefg_stat);
        read_double(ionode,fp,buffer,"vzzmin",&efg->vzzmin);
        read_double(ionode,fp,buffer,"umin",&efg->umin);
        read_double(ionode,fp,buffer,"reseta",&efg->reseta);
        read_double(ionode,fp,buffer,"resvzz",&efg->resvzz);
        read_double(ionode,fp,buffer,"resu",&efg->resu);
    }
    fclosep(ionode,fp);

    if (efg->ncefg < 1) {
        pError("ncefg must be >= 1\n");
        exit(1);
    }
    if (efg->lefg_stat && ( (efg->vzzmin >= 0.0) || (efg->umin >= 0.0) ) ) {
        pError("vzzmin and umin must be < 0\n");
        exit(1);
    }
    if (efg->lefg_stat && ( (efg->reseta <= 0.0) || (efg->resvzz <= 0.0) || (efg->resu <= 0.0) ) ) {
        pError("reseta, resvzz and resu must be > 0\n");
        exit(1);
    }
    efg->nbins_eta = (int) lround( 1.0 / efg->reseta );
    efg->nbins_vzz = (int) lround( - 2.0 * efg->vzzmin / efg->resvzz );
    efg->nbins_u   = (int) lround( - 2.0 * efg->umin   / efg->resu );
}
/******************************************************************************/
static void info_efg(bool ionode, EfgInfo* efg)
{
    if (!ionode) return;
    printlabel(true, "Electric field gradient (lefg)");
    printf("EFG of given configurations\n");
    if (efg->lefg_restart) printf("EFG read from file                   :   EFGALL\n");
    else                   printf("configurations read from file        :   TRAJFF\n");
    printf("number of configurations ncefg       = %d\n",efg->ncefg);
    printf("distributions ( lefg_stat )          = %s\n",efg->lefg_stat ? "true" : "false");
    if (efg->lefg_stat) {
        printf("vzz range , resolution               = %10.4f%10.4f\n",efg->vzzmin,efg->resvzz);
        printf("eta resolution                       = %10.4f\n",efg->reseta);
        printf("U_i range , resolution               = %10.4f%10.4f\n",efg->umin,efg->resu);
    }
    printf("output : EFGALL , NMRFF\n");
    if (efg->lefg_stat) printf("         DTVZZFF , DTETAFF , DTIBUFF\n");
    putchar('\n');
}
/******************************************************************************/
/* eigenvalues of a symmetric EFG tensor sorted as |w1| <= |w2| <= |w3|       */
/* and asymmetry eta = ( w1 - w2 ) / w3                                       */
void efg_principal(double t[3][3], double w[3], double* eta)
{
    double v[9];
    for(int i=0;i<3;i++) for(int j=0;j<3;j++) v[3*i+j]=t[i][j];
    if (LAPACKE_dsyev(LAPACK_ROW_MAJOR,'N','U',3,v,3,w)!=0) {
        fprintf(stderr,"ERROR: LAPACKE_dsyev failed in efg_principal\n");
        exit(-1);
    }
    for(int i=0;i<2;i++){ /* sort by increasing absolute value */
        int imin=i;
        for(int j=i+1;j<3;j++) if (fabs(w[j])<fabs(w[imin])) imin=j;
        double tmp=w[i]; w[i]=w[imin]; w[imin]=tmp;
    }
    *eta = (w[2]!=0.0) ? (w[0]-w[1])/w[2] : 0.0;
}
/******************************************************************************/
static void stat_add(EfgInfo* efg, int it, double vzz, double eta, double u[5])
{
    int k = (int) ( ( vzz - efg->vzzmin ) / efg->resvzz );
    if ( (k >= 0) && (k < efg->nbins_vzz) ) efg->dvzz[it*efg->nbins_vzz+k] += 1.0;
    k = (int) ( eta / efg->reseta );
    if (k == efg->nbins_eta) k = efg->nbins_eta - 1; /* eta = 1 */
    if ( (k >= 0) && (k < efg->nbins_eta) ) efg->deta[it*efg->nbins_eta+k] += 1.0;
    for (int i=0;i<5;i++) {
        k = (int) ( ( u[i] - efg->umin ) / efg->resu );
        if ( (k >= 0) && (k < efg->nbins_u) ) efg->du[(it*5+i)*efg->nbins_u+k] += 1.0;
    }
}
/******************************************************************************/
/* normalised distributions (integral = 1) per type, column 1 = all ions      */
static void stat_write(bool ionode, Global* simu, IonType* types, EfgInfo* efg)
{
    if (!ionode) return;
    size_t nt=simu->ntype;
    for (size_t it=0;it<=nt;it++) {
        double s=0.0;
        for (int k=0;k<efg->nbins_vzz;k++) s+=efg->dvzz[it*efg->nbins_vzz+k];
        s*=efg->resvzz;
        if (s>0.0) for (int k=0;k<efg->nbins_vzz;k++) efg->dvzz[it*efg->nbins_vzz+k]/=s;
        s=0.0;
        for (int k=0;k<efg->nbins_eta;k++) s+=efg->deta[it*efg->nbins_eta+k];
        s*=efg->reseta;
        if (s>0.0) for (int k=0;k<efg->nbins_eta;k++) efg->deta[it*efg->nbins_eta+k]/=s;
        for (int i=0;i<5;i++) {
            s=0.0;
            for (int k=0;k<efg->nbins_u;k++) s+=efg->du[(it*5+i)*efg->nbins_u+k];
            s*=efg->resu;
            if (s>0.0) for (int k=0;k<efg->nbins_u;k++) efg->du[(it*5+i)*efg->nbins_u+k]/=s;
        }
    }
    FILE* fp=fopen("DTVZZFF","w");
    fprintf(fp,"#            vzz %16s","ALL");
    for (size_t it=0;it<nt;it++) fprintf(fp,"%16s",types[it].atypit);
    fprintf(fp,"\n");
    for (int k=0;k<efg->nbins_vzz;k++) {
        fprintf(fp,"%16.8e",efg->vzzmin+((double)k+0.5)*efg->resvzz);
        for (size_t it=0;it<=nt;it++) fprintf(fp,"%16.8e",efg->dvzz[it*efg->nbins_vzz+k]);
        fprintf(fp,"\n");
    }
    fclose(fp);
    fp=fopen("DTETAFF","w");
    fprintf(fp,"#            eta %16s","ALL");
    for (size_t it=0;it<nt;it++) fprintf(fp,"%16s",types[it].atypit);
    fprintf(fp,"\n");
    for (int k=0;k<efg->nbins_eta;k++) {
        fprintf(fp,"%16.8e",((double)k+0.5)*efg->reseta);
        for (size_t it=0;it<=nt;it++) fprintf(fp,"%16.8e",efg->deta[it*efg->nbins_eta+k]);
        fprintf(fp,"\n");
    }
    fclose(fp);
    fp=fopen("DTIBUFF","w");
    fprintf(fp,"# U_i distributions : columns U1 .. U5 for ALL , then for each type\n");
    fprintf(fp,"#              U %16s","ALL");
    for (size_t it=0;it<nt;it++) fprintf(fp,"%16s",types[it].atypit);
    fprintf(fp,"\n");
    for (int k=0;k<efg->nbins_u;k++) {
        fprintf(fp,"%16.8e",efg->umin+((double)k+0.5)*efg->resu);
        for (size_t it=0;it<=nt;it++) for (int i=0;i<5;i++) fprintf(fp,"%16.8e",efg->du[(it*5+i)*efg->nbins_u+k]);
        fprintf(fp,"\n");
    }
    fclose(fp);
}
/******************************************************************************/
/* one block of EFGALL (lefg_restart) : header as TRAJFF without the          */
/* coordinate line, column labels, then ia type vxx vyy vzz vxy vxz vyz       */
static void read_efgall_conf(bool ionode, FILE* fp, Global* simu, Cell* simuCell, Ion* ions)
{
    size_t size_t_;
    char str_[MAX_LEN+1];
    check_fscanf_fp_zu(&size_t_,"reading header (nion) in EFGALL\n");
    check_fscanf_fp_ss(str_,"reading header (configname) in EFGALL\n");
    for (int i=0;i<3;i++) for (int j=0;j<3;j++)
        check_fscanf_fp_lf(&simuCell->A[i][j],"reading header (cell) in EFGALL\n");
    lattice(simuCell);
    check_fscanf_fp_zu(&size_t_,"reading header (ntype) in EFGALL\n");
    for (size_t it=0;it<simu->ntype;it++) check_fscanf_fp_ss(str_,"reading header (types) in EFGALL\n");
    for (size_t it=0;it<simu->ntype;it++) check_fscanf_fp_zu(&size_t_,"reading header (nionit) in EFGALL\n");
    /* column labels : ia type vxx vyy vzz vxy vxz vyz */
    for (int k=0;k<8;k++) check_fscanf_fp_ss(str_,"reading column labels in EFGALL\n");
    for (size_t ia=0;ia<simu->nion;ia++) {
        double v[6];
        check_fscanf_fp_zu(&size_t_,"reading ion index in EFGALL\n");
        check_fscanf_fp_ss(str_,"reading ion type in EFGALL\n");
        for (int k=0;k<6;k++) check_fscanf_fp_lf(&v[k],"reading EFG in EFGALL\n");
        /* efgia is kept in internal units (e/A^3), EFGALL is in V/A^2 */
        ions[ia].efgia[0][0]=v[0]/COUL_UNIT;
        ions[ia].efgia[1][1]=v[1]/COUL_UNIT;
        ions[ia].efgia[2][2]=v[2]/COUL_UNIT;
        ions[ia].efgia[0][1]=ions[ia].efgia[1][0]=v[3]/COUL_UNIT;
        ions[ia].efgia[0][2]=ions[ia].efgia[2][0]=v[4]/COUL_UNIT;
        ions[ia].efgia[1][2]=ions[ia].efgia[2][1]=v[5]/COUL_UNIT;
    }
}
/******************************************************************************/
/* NMRFF block of the current configuration and distributions                 */
static void nmr_conf(bool ionode, FILE* fp, int ic, Global* simu, Ion* ions, bool vasp_sign, EfgInfo* efg)
{
    double sgn = vasp_sign ? -1.0 : 1.0;
    if (ionode) {
        fprintf(fp,"# config %8d\n",ic);
        fprintf(fp,"#     ia type              vxx              vyy              vzz              eta\n");
    }
    for (size_t ia=0;ia<simu->nion;ia++) {
        double t[3][3], w[3], eta, u[5];
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) t[i][j]=sgn*ions[ia].efgia[i][j]*COUL_UNIT;
        efg_principal(t,w,&eta);
        if (ionode) fprintf(fp,"%8zu  %-3s%17.8f%17.8f%17.8f%17.8f\n",ia+1,ions[ia].atypia,w[0],w[1],w[2],eta);
        if (efg->lefg_stat) {
            /* Czjzek components (fixed frame) */
            u[0] = 0.5 * t[2][2];
            u[1] = t[0][2] / sqrt(3.0);
            u[2] = t[1][2] / sqrt(3.0);
            u[3] = t[0][1] / sqrt(3.0);
            u[4] = ( t[0][0] - t[1][1] ) / ( 2.0 * sqrt(3.0) );
            stat_add(efg, 0, w[2], eta, u);
            stat_add(efg, (int) ions[ia].typia + 1, w[2], eta, u);
        }
    }
}
/******************************************************************************/
void efg_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types,
              FieldInfo* field, MDInfo* md, ThermoInfo* thermo, EfgInfo* efg)
{
    if ( (!efg->lefg_restart) && (!field->lcoulombic) ) {
        pError("lefg needs lcoulombic true (or lefg_restart true)\n");
        exit(1);
    }
    info_efg(ionode, efg);
    size_t nt=simu->ntype;
    if (efg->lefg_stat) {
        efg->dvzz=calloc((nt+1)*efg->nbins_vzz,sizeof(double));
        efg->deta=calloc((nt+1)*efg->nbins_eta,sizeof(double));
        efg->du  =calloc((nt+1)*5*efg->nbins_u,sizeof(double));
    }
    FILE* fin;
    if (efg->lefg_restart) fin=fopenp(ionode,"EFGALL","r");
    else {
        fin=fopenp(ionode,"TRAJFF","r");
        field->coul->doefg=true;
        remove("EFGALL");
    }
    FILE* fnmr=NULL;
    if (ionode) fnmr=fopen("NMRFF","w");
    bool vasp_sign = field->lcoulombic ? field->coul->lefg_vasp_sign : false;

    for (int ic=1;ic<=efg->ncefg;ic++) {
        if (efg->lefg_restart) {
            read_efgall_conf(ionode, fin, simu, simuCell, ions);
        }
        else {
            read_next_traj(ionode, fin, simu, simuCell, ions);
            /* k vectors and Verlet lists follow the cell of each configuration */
            set_param_kmesh(field->ewald->km, simuCell, field->ewald->alphaES);
            reorder_kmesh(field->ewald->km);
            if (simu->lverletList) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
            engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
            if (ic == 1) info_thermo(ionode, 0, 0, NULL, simuCell, simu, field, md, thermo);
            write_efgall(ionode, "EFGALL", "a", simu, simuCell, types, ions);
        }
        io_node printf("config : [ %8d / %8d ]\n",ic,efg->ncefg);
        nmr_conf(ionode, fnmr, ic, simu, ions, vasp_sign, efg);
    }
    fclosep(ionode,fin);
    if (ionode) fclose(fnmr);
    if (efg->lefg_stat) {
        stat_write(ionode, simu, types, efg);
        free(efg->dvzz); free(efg->deta); free(efg->du);
    }
}
