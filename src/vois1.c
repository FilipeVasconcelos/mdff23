#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "control.h"
#include "io.h"
#include "vois1.h"
/******************************************************************************/
/* lvois1 : first neighbours of every ion in the configurations of TRAJFF     */
/* (as calc = 'vois1' of mdff, voisin.f90)                                    */
/*  vois1algo fixed : the neighbours of i are the ions j closer than          */
/*                    cutvois1 of the pair of types                           */
/*  vois1algo sann  : solid angle nearest neighbours, van Meel et al.,        */
/*                    J. Chem. Phys. 136, 234107 (2012), no parameter         */
/*  VOIS1FF : for each configuration, ion, number of neighbours Nb and the    */
/*            number of neighbours of each type                               */
/*  DTNBFF  : distribution P(Nb), for all ions and for each type              */
/******************************************************************************/
/******************************************************************************/
void init_vois1(bool ionode, char* filename, Global* simu, VoisInfo* vois)
{
    vois->nconf=0;
    vois->vois1algo=-1;
    vois->nbmax=20;
    for (int i=0;i<NTYPEMAX;i++) for (int j=0;j<NTYPEMAX;j++) vois->cutvois1[i][j]=0.0;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_int(ionode,fp,buffer,"nconf",&vois->nconf);
        read_int(ionode,fp,buffer,"nbmax",&vois->nbmax);
        read_string(ionode,fp,buffer,"vois1algo",&vois->vois1algo,VOIS1ALGO);
        read_double_types(ionode,fp,buffer,simu->ntype,"cutvois1",vois->cutvois1);
    }
    fclosep(ionode,fp);
    for (size_t it=0;it<simu->ntype;it++)
        for (size_t jt=0;jt<it;jt++) vois->cutvois1[it][jt]=vois->cutvois1[jt][it];

    if (vois->nconf < 1) {
        pError("nconf must be >= 1 (number of configurations in TRAJFF)\n");
        exit(1);
    }
    if (vois->vois1algo < 0) {
        pError("vois1algo must be given : fixed or sann\n");
        exit(1);
    }
    if (vois->nbmax < 1) {
        pError("nbmax must be >= 1\n");
        exit(1);
    }
    if ( (vois->vois1algo==1) && (simu->cutshortrange <= 0.0) ) {
        pError("vois1algo sann : cutshortrange must be given (candidates within 0.75 cutshortrange)\n");
        exit(1);
    }
    if (vois->vois1algo==0) {
        for (size_t it=0;it<simu->ntype;it++) for (size_t jt=it;jt<simu->ntype;jt++) {
            if (vois->cutvois1[it][jt] <= 0.0) {
                pError("vois1algo fixed : cutvois1 must be > 0 for every pair of types\n");
                exit(1);
            }
        }
    }
    vois->dib=calloc((simu->ntype+1)*(vois->nbmax+1),sizeof(long));
}
/******************************************************************************/
static void info_vois1(bool ionode, Global* simu, IonType* types, VoisInfo* vois)
{
    if (!ionode) return;
    printlabel(true, "First neighbours (lvois1)");
    printf("configurations read from file        :   TRAJFF\n");
    printf("number of configurations nconf       = %d\n",vois->nconf);
    if (vois->vois1algo==0) {
        printf("fixed distance algorithm\n");
        printf("first neighbour sphere cutoff radius for each pair of types\n");
        for (size_t it=0;it<simu->ntype;it++) for (size_t jt=it;jt<simu->ntype;jt++)
            printf("%-3s%-3s%12.5f\n",types[it].atypit,types[jt].atypit,vois->cutvois1[it][jt]);
    }
    else {
        printf("the solid-angle based nearest-neighbor algorithm (SANN)\n");
        printf("J. Chem. Phys. 136, 234107 (2012); http://dx.doi.org/10.1063/1.4729313\n");
        printf("Jacobus A. van Meel, Laura Filion, Chantal Valeriani, and Daan Frenkel\n");
        printf("candidates within 0.75 cutshortrange = %12.5f\n",0.75*simu->cutshortrange);
    }
    printf("largest number of neighbours nbmax   = %d\n",vois->nbmax);
    printf("output : VOIS1FF , DTNBFF\n");
    putchar('\n');
}
/******************************************************************************/
/* number of neighbours of the SANN algorithm (steps 3 to 6) :                */
/* smallest m >= 3 such that R(m) = sum_{j=1,m} r(j) / (m - 2) <= r(m+1)      */
/* r(1) <= r(2) <= ... sorted distances of the ncand candidates               */
int sann_nb(size_t ia, double* dsort, int ncand)
{
    if (ncand < 4) {
        fprintf(stderr,"ERROR in sann : ion %zu has only %d candidates, increase cutshortrange (candidates within 0.75 cutshortrange)\n",ia+1,ncand);
        exit(1);
    }
    int m=3;
    double sumr=dsort[0]+dsort[1]+dsort[2];
    while (1) {
        if (m+1 > ncand) {
            fprintf(stderr,"ERROR in sann : ion %zu has only %d candidates, increase cutshortrange (candidates within 0.75 cutshortrange)\n",ia+1,ncand);
            exit(1);
        }
        if (sumr <= (double)(m-2)*dsort[m]) break;
        m++;
        sumr+=dsort[m-1];
    }
    return m;
}
/******************************************************************************/
typedef struct { double r; int j; } Cand;
static int cmp_cand(const void* a, const void* b)
{
    const Cand* x=a; const Cand* y=b;
    if (x->r < y->r) return -1;
    if (x->r > y->r) return  1;
    return (x->j > y->j) - (x->j < y->j);
}
/******************************************************************************/
static void vois1_conf(Global* simu, Cell* simuCell, Ion* ions, VoisInfo* vois, FILE* fp)
{
    size_t nion=simu->nion, nt=simu->ntype;
    double rcand=0.75*simu->cutshortrange;
    double* sx=malloc(nion*sizeof(double));
    double* sy=malloc(nion*sizeof(double));
    double* sz=malloc(nion*sizeof(double));
    for (size_t ia=0;ia<nion;ia++) {
        sx[ia]=ions[ia].rx; sy[ia]=ions[ia].ry; sz[ia]=ions[ia].rz;
        kardir(&sx[ia],&sy[ia],&sz[ia],simuCell->B);
    }
    Cand* cand=malloc(nion*sizeof(Cand));
    int* spec=malloc(nt*sizeof(int));
    fprintf(fp,"#atom    nb_neighbors       ... of different types ... \n");
    for (size_t ia=0;ia<nion;ia++) {
        size_t it=ions[ia].typia;
        int ncand=0;
        for (size_t ja=0;ja<nion;ja++) {
            if (ja==ia) continue;
            double rxij=sx[ia]-sx[ja], ryij=sy[ia]-sy[ja], rzij=sz[ia]-sz[ja];
            pbc(&rxij,&ryij,&rzij,simuCell->A);
            double r=sqrt(rxij*rxij+ryij*ryij+rzij*rzij);
            double rc = (vois->vois1algo==0) ? vois->cutvois1[it][ions[ja].typia] : rcand;
            if (r < rc) { cand[ncand].r=r; cand[ncand].j=(int)ja; ncand++; }
        }
        int nb;
        if (vois->vois1algo==0) nb=ncand;
        else {
            qsort(cand,ncand,sizeof(Cand),cmp_cand);
            double* d=malloc((ncand>0?ncand:1)*sizeof(double));
            for (int k=0;k<ncand;k++) d[k]=cand[k].r;
            nb=sann_nb(ia,d,ncand);
            free(d);
        }
        if (nb > vois->nbmax) {
            fprintf(stderr,"ERROR: ion %zu has %d neighbours > nbmax = %d (increase nbmax)\n",ia+1,nb,vois->nbmax);
            exit(1);
        }
        for (size_t jt=0;jt<nt;jt++) spec[jt]=0;
        for (int k=0;k<nb;k++) spec[ions[cand[k].j].typia]++;
        fprintf(fp,"%6zu%6d",ia+1,nb);
        for (size_t jt=0;jt<nt;jt++) fprintf(fp,"%6d",spec[jt]);
        fputc('\n',fp);
        vois->dib[0*(vois->nbmax+1)+nb]++;
        vois->dib[(it+1)*(vois->nbmax+1)+nb]++;
    }
    free(spec); free(cand); free(sx); free(sy); free(sz);
}
/******************************************************************************/
void vois1_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, VoisInfo* vois)
{
    info_vois1(ionode, simu, types, vois);
    FILE* fptraj=fopenp(ionode, "TRAJFF","r");
    FILE* fp = ionode ? fopen("VOIS1FF","w") : NULL;
    for (int ic=0;ic<vois->nconf;ic++) {
        read_next_traj(ionode, fptraj, simu, simuCell, ions);
        if (ionode) vois1_conf(simu, simuCell, ions, vois, fp);
    }
    fclosep(ionode,fptraj);
    if (!ionode) { free(vois->dib); return; }
    fclose(fp);
    /* P(Nb) : fraction of the ions (of each type) with Nb neighbours */
    fp=fopen("DTNBFF","w");
    fprintf(fp,"#nb    P(Nb) : ALL");
    for (size_t it=0;it<simu->ntype;it++) fprintf(fp," %s",types[it].atypit);
    fputc('\n',fp);
    for (int nb=0;nb<=vois->nbmax;nb++) {
        fprintf(fp,"%6d",nb);
        for (size_t it=0;it<=simu->ntype;it++) {
            double n = (it==0) ? (double)simu->nion : (double)types[it-1].nionit;
            fprintf(fp,"%12.6f",(double)vois->dib[it*(vois->nbmax+1)+nb]/(n*vois->nconf));
        }
        fputc('\n',fp);
    }
    fclose(fp);
    printf("write VOIS1FF and DTNBFF\n");
    free(vois->dib);
}
