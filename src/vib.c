/******************************************************************************/
/* vibrational analysis of a configuration (ISCFF) :                          */
/*   vib      : hessian, eigenvalues (EIGFF), dos (DOSFF), modes (VECTFF)     */
/*   vib+dos  : dos from (nkphon+1)^3 k-points (DOSKFF)                       */
/*   vib+band : phonon band along a path ks -> kf (DOSKFF)                    */
/*   vib+fvib : vib, then vibrational free energy of the inherent structures  */
/*              (EIGFF and ISTHFF) histogrammed by energy (VIBFF)             */
/*   vib+gmod : vib, then configurations displaced along each normal mode of  */
/*              the last configuration, quantum oscillator at tempmod (MODFF) */
/* same methods and outputs as vib.f90 in mdff (Fortran)                      */
/* frequencies are sqrt(eigenvalues) of the dynamical matrix, H/sqrt(mi mj)   */
/* unit : (eV/amu)^1/2 / angstrom (massit = 1 by default)                     */
/******************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <lapacke.h>
#include "io.h"
#include "control.h"
#include "constants.h"
#include "config.h"
#include "cell.h"
#include "field.h"
#include "nmlj.h"
#include "mathff.h"
#include "vib.h"

/******************************************************************************/
void init_vib(bool ionode, char* filename, VibInfo* vib){

    // default values (same as mdff vib_default_tag)
    vib->vibcalc=0;
    vib->nconf=0;
    vib->resdos=0.0;
    vib->omegamax=0.0;
    vib->ncell=0;
    vib->nkphon=0;
    vib->lwrite_vectff=false;
    strcpy(vib->path,"G-X");
    for (int i=0;i<3;i++) { vib->ks[i]=0.0; vib->kf[i]=0.0; }
    vib->ngconf=0;
    vib->tempmod=0.0;

    char buffer[MAX_LEN+1];
    char vibcalc[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        if (strcmp(buffer,"vibcalc") == 0 ) {
            if (fscanf(fp,SCAN_WORD,vibcalc)==EOF) { pErrorVar("reading variable %s\n","vibcalc"); exit(1); }
            if      (strcmp(vibcalc,"vib")     ==0) vib->vibcalc=0;
            else if (strcmp(vibcalc,"vib+dos") ==0) vib->vibcalc=1;
            else if (strcmp(vibcalc,"vib+band")==0) vib->vibcalc=2;
            else if (strcmp(vibcalc,"vib+fvib")==0) vib->vibcalc=3;
            else if (strcmp(vibcalc,"vib+gmod")==0) vib->vibcalc=4;
            else {
                pErrorVar("vibcalc %s not allowed (vib, vib+dos, vib+band, vib+fvib, vib+gmod)\n",vibcalc);
                exit(1);
            }
        }
        if (strcmp(buffer,"path") == 0 ) {
            if (fscanf(fp,SCAN_WORD,vib->path)==EOF) { pErrorVar("reading variable %s\n","path"); exit(1); }
        }
        if (strcmp(buffer,"ks") == 0 ) {
            if (fscanf(fp,"%lf %lf %lf",&vib->ks[0],&vib->ks[1],&vib->ks[2])!=3) { pErrorVar("reading variable %s\n","ks"); exit(1); }
        }
        if (strcmp(buffer,"kf") == 0 ) {
            if (fscanf(fp,"%lf %lf %lf",&vib->kf[0],&vib->kf[1],&vib->kf[2])!=3) { pErrorVar("reading variable %s\n","kf"); exit(1); }
        }
        read_int(ionode,fp,buffer,"nconf",&vib->nconf);
        read_double(ionode,fp,buffer,"resdos",&vib->resdos);
        read_double(ionode,fp,buffer,"omegamax",&vib->omegamax);
        read_int(ionode,fp,buffer,"ncell",&vib->ncell);
        read_int(ionode,fp,buffer,"nkphon",&vib->nkphon);
        read_bool(ionode,fp,buffer,"lwrite_vectff",&vib->lwrite_vectff);
        read_int(ionode,fp,buffer,"ngconf",&vib->ngconf);
        read_double(ionode,fp,buffer,"tempmod",&vib->tempmod);
    }
    fclosep(ionode,fp);

    if (vib->resdos <= 0.0) { pError("vib : resdos must be > 0\n"); exit(1); }
    if (vib->nconf  <= 0  ) { pError("vib : nconf must be > 0\n"); exit(1); }
    bool lk = (vib->vibcalc==1) || (vib->vibcalc==2);
    if (lk && vib->ncell <= 0)  { pError("vib : ncell must be > 0 (vib+dos, vib+band)\n"); exit(1); }
    if (lk && vib->nkphon <= 1) { pError("vib : nkphon must be > 1 (vib+dos, vib+band)\n"); exit(1); }
    if (vib->vibcalc==4 && (vib->ngconf <= 0 || vib->tempmod <= 0.0)) {
        pError("vib : vib+gmod needs ngconf > 0 and tempmod > 0 (K)\n"); exit(1);
    }
    vib->pandos = (int) ( vib->omegamax / vib->resdos ) + 1;
    info_vib(ionode, vib);
}

/******************************************************************************/
void info_vib(bool ionode, VibInfo* vib){
    if (ionode) {
        char* label[5]={"vib","vib+dos","vib+band","vib+fvib","vib+gmod"};
        printlabel(true, "Vibrational analysis");
        printf("vibcalc                                 = %s\n", label[vib->vibcalc]);
        printf("number of config. in ISCFF              = %d\n", vib->nconf);
        printf("resolution of the dos (resdos)          = %f\n", vib->resdos);
        printf("maximum frequency (omegamax)            = %f\n", vib->omegamax);
        printf("number of bins                          = %d\n", vib->pandos);
#ifdef PHYSICAL_UNITS
        printf("unit of the frequencies omega           = (eV/amu)^1/2 / angstrom\n");
        printf("omega / 2pi in THz                      = omega x %f\n", TIME_UNIT/TPI);
#endif
        if ( (vib->vibcalc==1) || (vib->vibcalc==2) ) {
            printf("ncell                                   = %d\n", vib->ncell);
            printf("nkphon                                  = %d\n", vib->nkphon);
        }
        if (vib->vibcalc==3) {
            printf("vibrational free energy of the inherent structures : ISTHFF, EIGFF -> VIBFF\n");
        }
        if (vib->vibcalc==4) {
            printf("configurations generated for each mode  = %d\n", vib->ngconf);
            printf("temperature of the modes (tempmod)      = %f K\n", vib->tempmod);
            printf("save configurations in file             : MODFF\n");
        }
        if (vib->vibcalc==2) {
            printf("path %s : %f %f %f -> %f %f %f\n", vib->path,
                   vib->ks[0],vib->ks[1],vib->ks[2],vib->kf[0],vib->kf[1],vib->kf[2]);
        }
        putchar('\n');
    }
}

/******************************************************************************/
/* pairs within the cutoff : nearest image vector and 3x3 block of hessian    */
typedef struct {
    int ia, ja;
    double r[3];
    double h[3][3];   /* d2U / dr_ia dr_ja */
} HessPair;

/* hessian of the n-m lennard-jones potential (as mdff hessian)               */
/* layout of hess (n = 3 nion) : x of ion ia at ia, y at nion+ia, z at 2nion+ia */
static void hessian(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field,
                    double* hess, HessPair** ppairs, size_t* npairs){

    size_t nion = simu->nion;
    size_t n = 3*nion;
    NmljInfo* nmlj = field->nmlj;
    for (size_t k=0;k<n*n;k++) hess[k]=0.0;

    double (*rd)[3] = malloc(nion*sizeof(*rd));
    for (size_t ia=0;ia<nion;ia++){
        rd[ia][0]=ions[ia].rx; rd[ia][1]=ions[ia].ry; rd[ia][2]=ions[ia].rz;
        kardir(&rd[ia][0],&rd[ia][1],&rd[ia][2],simuCell->B);
    }
    size_t cap = 1024, np = 0;
    HessPair* pairs = malloc(cap*sizeof(*pairs));

    for (size_t ia=0;ia<nion;ia++){
        for (size_t ja=ia+1;ja<nion;ja++){
            double r[3] = { rd[ia][0]-rd[ja][0], rd[ia][1]-rd[ja][1], rd[ia][2]-rd[ja][2] };
            pbc(&r[0],&r[1],&r[2],simuCell->A);
            double rijsq = r[0]*r[0]+r[1]*r[1]+r[2]*r[2];
            if (rijsq >= simu->cutsrsq) continue;
            int p1 = ions[ia].typia;
            int p2 = ions[ja].typia;
            double p = nmlj->plj[p1][p2], q = nmlj->qlj[p1][p2];
            double sr = sqrt(nmlj->sigsq[p1][p2]/rijsq);
            double c1 = ( nmlj->fc[p1][p2] / nmlj->sigsq[p1][p2] ) *
                        ( (p+2.0)*pow(sr,p+4.0) - (q+2.0)*pow(sr,q+4.0) );
            double c2 = nmlj->fc[p1][p2] * ( pow(sr,q+2.0) - pow(sr,p+2.0) );
            double h[3][3];
            for (int a=0;a<3;a++){
                for (int b=0;b<3;b++){
                    h[a][b] = r[a]*r[b]*c1 + ( a==b ? c2 : 0.0 );
                    hess[(a*nion+ia)*n + b*nion+ja] = h[a][b];
                    hess[(b*nion+ja)*n + a*nion+ia] = h[a][b];
                }
            }
            if (np+2 > cap) { cap*=2; pairs=realloc(pairs,cap*sizeof(*pairs)); }
            /* both orders (ia,ja) and (ja,ia) */
            pairs[np].ia=ia; pairs[np].ja=ja;
            pairs[np+1].ia=ja; pairs[np+1].ja=ia;
            for (int a=0;a<3;a++){
                pairs[np].r[a]=r[a]; pairs[np+1].r[a]=-r[a];
                for (int b=0;b<3;b++){ pairs[np].h[a][b]=h[a][b]; pairs[np+1].h[a][b]=h[b][a]; }
            }
            np+=2;
        }
    }
    /* diagonal blocks : - sum of the off diagonal ones */
    for (size_t ia=0;ia<nion;ia++){
        for (int a=0;a<3;a++){
            for (int b=0;b<3;b++){
                double t=0.0;
                for (size_t ja=0;ja<nion;ja++){
                    if (ja==ia) continue;
                    t += hess[(a*nion+ia)*n + b*nion+ja];
                }
                hess[(a*nion+ia)*n + b*nion+ia] = -t;
            }
        }
    }
    free(rd);
    *ppairs=pairs;
    *npairs=np;
}

/******************************************************************************/
/* hessian => dynamical matrix of the supercell : H_ia,jb / sqrt(m_i m_j)     */
/* the displacement of ion i in a mode of eigenvector e is e_i / sqrt(m_i)    */
static void mass_weight(size_t nion, Ion* ions, IonType* types, double* hess){
    size_t n = 3*nion;
    double* sqinv = malloc(n*sizeof(*sqinv));
    for (size_t ia=0;ia<nion;ia++)
        for (int a=0;a<3;a++) sqinv[a*nion+ia] = 1.0/sqrt(types[ions[ia].typia].massit);
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++) hess[i*n+j] *= sqinv[i]*sqinv[j];
    free(sqinv);
}

/******************************************************************************/
/* dynamical matrix at k, 3 ntype x 3 ntype, hermitian (as dynmat in mdff)    */
/* p and q are two atoms of the primitive cell (= two types), Nc the number   */
/* of primitive cells in the supercell :                                      */
/* D_pa,qb(k) = 1/(Nc sqrt(m_p m_q)) sum_{i in p, j in q} H_ia,jb             */
/*                                                   exp(i k.(r_j - r_i))     */
/* The term i = j is the diagonal block of the hessian, - sum_{j/=i} H_ia,jb :*/
/* each pair gives its phase to the block p,q and removes H_ia,jb from p,p    */
static void dyn_matrix_k(Global* simu, Ion* ions, IonType* types, HessPair* pairs, size_t npairs,
                         double kx, double ky, double kz, int nt, double complex* D){
    int n = 3*nt;
    for (int k=0;k<n*n;k++) D[k]=0.0;
    for (size_t ip=0;ip<npairs;ip++){
        HessPair* P = &pairs[ip];
        /* P->r is r_ia - r_ja */
        double kr = - ( kx*P->r[0] + ky*P->r[1] + kz*P->r[2] );
        double s = sin(0.5*kr);
        double complex phasem1 = -2.0*s*s + I*sin(kr);   /* exp(i kr) - 1 */
        int si = 3*ions[P->ia].typia;
        int sj = 3*ions[P->ja].typia;
        for (int a=0;a<3;a++){
            for (int b=0;b<3;b++){
                if (si==sj) D[(si+a)*n + sj+b] += P->h[a][b] * phasem1;
                else {
                    D[(si+a)*n + sj+b] += P->h[a][b] * ( 1.0 + phasem1 );
                    D[(si+a)*n + si+b] -= P->h[a][b];
                }
            }
        }
    }
    /* nion / nt = number of primitive cells */
    for (int i=0;i<n;i++)
        for (int j=0;j<n;j++)
            D[i*n+j] *= nt / ( simu->nion * sqrt(types[i/3].massit*types[j/3].massit) );
}

/******************************************************************************/
/* vib+gmod : for each mode i >= 4 of the last configuration, ngconf          */
/* configurations displaced along this mode only. The mass-weighted normal    */
/* coordinate q_i is drawn from a gaussian of variance                        */
/*   < q_i^2 > = hbar / ( 2 omega_i ) coth ( hbar omega_i / 2 kT )            */
/* (quantum harmonic oscillator at T = tempmod, classical limit kT/omega_i^2) */
/* Rossano et al., J. Phys. Chem. B 109, 7245 (2005), eq. 11                  */
/* displacement of ion a : e_i(a) q_i / sqrt(m_a) ; MODFF in POSFF format     */
/* modes with omega^2 <= 0 are not populated                                  */
static void generate_modes(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types,
                           VibInfo* vib, double* deig, double* hess)
{
    size_t nion=simu->nion, n=3*nion;
    const double hbar = 6.582119569e-4 * TIME_UNIT; /* eV x internal time unit */
    const double kt = BOLTZ_UNIT * vib->tempmod;
    if (ionode) {
        printf("\ngenerate %d configurations for each mode at temperature = %8.3f K\n",vib->ngconf,vib->tempmod);
        printf("save configurations in file          : MODFF\n");
        printf("Method:\ngaussian distributions of normal coordinates\n");
        printf("equation 11 of J.Phys.Chem.B 2005, 109, 7245\n\n");
    }
    FILE* fp = ionode ? fopen("MODFF","w") : NULL;
    double* d=malloc(n*sizeof(double));
    for (size_t im=3;im<n;im++) {
        if (deig[im] <= 0.0) continue;
        double omeg = sqrt(deig[im]);
        double dexpo = exp(-hbar*omeg/kt);
        double xsq = hbar*(1.0+dexpo)/(2.0*omeg*(1.0-dexpo));
        for (int ig=0;ig<vib->ngconf;ig++) {
            double q = box_muller(0.0, sqrt(xsq));
            for (size_t ia=0;ia<nion;ia++) {
                double sqinv = 1.0/sqrt(types[ions[ia].typia].massit);
                d[ia]        = hess[ia*n+im]          * q * sqinv;
                d[nion+ia]   = hess[(nion+ia)*n+im]   * q * sqinv;
                d[2*nion+ia] = hess[(2*nion+ia)*n+im] * q * sqinv;
            }
            if (ionode) {
                fprintf(fp,"%6zu\n%s\n",nion,simu->configname);
                for (int i=0;i<3;i++) fprintf(fp,"%20.12f%20.12f%20.12f\n",simuCell->A[i][0],simuCell->A[i][1],simuCell->A[i][2]);
                fprintf(fp,"%4zu\n",simu->ntype);
                for (size_t it=0;it<simu->ntype;it++) fprintf(fp," %s",types[it].atypit);
                fputc('\n',fp);
                for (size_t it=0;it<simu->ntype;it++) fprintf(fp," %zu",types[it].nionit);
                fprintf(fp,"\nCartesian\n");
                for (size_t ia=0;ia<nion;ia++) {
                    fprintf(fp,"%-2s%20.12e%20.12e%20.12e",ions[ia].atypia,ions[ia].rx+d[ia],ions[ia].ry+d[nion+ia],ions[ia].rz+d[2*nion+ia]);
                    for (int k=0;k<6;k++) fprintf(fp,"%20.12e",0.0);
                    fputc('\n',fp);
                }
            }
        }
    }
    free(d);
    if (ionode) fclose(fp);
}

/******************************************************************************/
/* vib+fvib : frequency dependent part of the vibrational free energy of the  */
/* inherent structures (S. Sastry), per ion and in units of kT :              */
/*   fvib = 1/(2N) sum_{i>3, w_i^2>0} ln(w_i^2) x 3N / (3N - nskip)           */
/* (nskip : 3 translations + the negative eigenvalues). The energies eIS of   */
/* ISTHFF (written by lopt) are histogrammed in 100 bins : VIBFF gives, for   */
/* each bin with a structure, eIS, the mean fvib and the density P(eIS)       */
static void fvibcalc(bool ionode, Global* simu, VibInfo* vib)
{
    if (!ionode) return;
    const int nbin=100;
    size_t n=3*simu->nion;
    int nconf=vib->nconf;
    double* ener=malloc(nconf*sizeof(double));
    double* fvib=calloc(nconf,sizeof(double));
    double* eig=malloc(n*sizeof(double));
    char line[1024];
    FILE* fth=fopen("ISTHFF","r");
    if (fth==NULL) { pError("vib+fvib : ISTHFF not found (written by lopt)\n"); exit(1); }
    for (int i=0;i<2;i++) if (fgets(line,sizeof(line),fth)==NULL) { pError("vib+fvib : reading ISTHFF header\n"); exit(1); }
    double emin=1e300, emax=-1e300;
    for (int ic=0;ic<nconf;ic++) {
        int iconf; double e;
        if (fgets(line,sizeof(line),fth)==NULL || sscanf(line,"%d %lf",&iconf,&e)!=2) {
            pError("vib+fvib : reading ISTHFF (nconf lines expected)\n"); exit(1);
        }
        ener[ic]=e;
        if (e>emax) emax=e;
        if (e<emin) emin=e;
    }
    fclose(fth);
    FILE* fe=fopen("EIGFF","r");
    for (int ic=0;ic<nconf;ic++) {
        for (size_t i=0;i<n;i++) if (fscanf(fe,"%lf",&eig[i])!=1) { pError("vib+fvib : reading EIGFF\n"); exit(1); }
        int nskip=3;
        for (size_t j=3;j<n;j++) {
            if (eig[j] < 0.0) nskip++;
            else fvib[ic]+=log(eig[j]);
        }
        if (nskip>3) printf("%d %d\n",ic+1,nskip);
        fvib[ic] *= (double)n / ( 2.0*simu->nion * ((double)n - nskip) );
    }
    fclose(fe);
    double de=fabs(emax-emin)/nbin;
    if (de==0.0) de=1.0; /* all the energies equal : one bin of width 1 */
    double* hn=calloc(nbin,sizeof(double));
    double* hf=calloc(nbin,sizeof(double));
    for (int ic=0;ic<nconf;ic++) {
        int ind=(int)((ener[ic]-emin)/de);
        if (ind>nbin-1) ind=nbin-1; /* emax goes into the last bin */
        hn[ind]+=1.0;
        hf[ind]+=fvib[ic];
    }
    FILE* fv=fopen("VIBFF","w");
    double fav=0.0, pof=0.0;
    for (int i=0;i<nbin;i++) {
        if (hn[i]==0.0) continue;
        fprintf(fv,"  %14.6E  %14.6E  %14.6E\n",emin+(i+0.5)*de,hf[i]/hn[i],hn[i]/(de*nconf));
        fav+=hf[i]; pof+=hn[i];
    }
    fclose(fv);
    printf("mean fvib = %f over %.0f inherent structures\n",fav/pof,pof);
    printf("write VIBFF\n");
    free(ener); free(fvib); free(eig); free(hn); free(hf);
}

/******************************************************************************/
void vib_main(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, VibInfo* vib){

    if (!field->lnmlj || field->lcoulombic || field->lbmhft || field->lbmhftd) {
        pError("vib : only n-m lennard-jones potentials are implemented (as in mdff)\n");
        exit(1);
    }
    size_t nion = simu->nion;
    size_t n = 3*nion;
    int nt = (int) simu->ntype;
    for (int it=0;it<nt;it++) {
        if (types[it].massit <= 0.0) { pError("vib : massit must be > 0\n"); exit(1); }
        /* one type for each atom of the primitive cell, even for the same species */
        if ( ( (vib->vibcalc==1) || (vib->vibcalc==2) ) && types[it].nionit != types[0].nionit) {
            pError("vib : vib+dos and vib+band need one type for each atom of the primitive cell\n");
            pError("      (all the types must have the same number of ions)\n");
            exit(1);
        }
    }
    int nbin = vib->pandos + 2; /* bins 0 .. pandos+1 */
    double* hess = malloc(n*n*sizeof(*hess));
    double* deig = malloc(n*sizeof(*deig));
    int* dostab    = calloc(nbin,sizeof(*dostab));
    int* dostabtot = calloc(nbin,sizeof(*dostabtot));
    long (*dostabk)[3*NTYPEMAX+1] = calloc(nbin,sizeof(*dostabk));
    size_t nk = 0;

    /* vib+fvib and vib+gmod start with the analysis of vib */
    bool lplain = (vib->vibcalc==0) || (vib->vibcalc>=3);
    FILE *feig=NULL, *fvect=NULL, *fdos=NULL;
    if (ionode && lplain) {
        feig =fopen("EIGFF","w");
        fdos =fopen("DOSFF","w");
        fvect=fopen("VECTFF","w");
        fprintf(fvect,"       #rx               ry             dx              dy              rx              rz              dx             dz              ry              rz              dy             dz           eigenvalue\n");
    }
    io_node printf("hessian dimension %zu x %zu\n",n,n);

    FILE* fp=fopenp(ionode, "ISCFF","r");
    for (int ic=0;ic<vib->nconf;ic++){
        io_node printf("read config %d\n",ic+1);
        read_next_traj(ionode, fp, simu, simuCell, ions);
        HessPair* pairs; size_t npairs;
        hessian(simu, simuCell, ions, field, hess, &pairs, &npairs);

        if (lplain) {
            io_node printf("start diagonalization\n");
            mass_weight(nion, ions, types, hess);
            lapack_int info = LAPACKE_dsyev(LAPACK_ROW_MAJOR,'V','U',(lapack_int) n,hess,(lapack_int) n,deig);
            if (info != 0) {
                pErrorVar("vib : improper termination of dsyev info = %d\n",(int) info);
                exit(1);
            }
            io_node printf("hessian diagonalisation ok\n");
            if (ionode) for (size_t im=0;im<n;im++) fprintf(feig,"%24.10f\n",deig[im]);
            for (int i=0;i<nbin;i++) dostab[i]=0;
            /* the 3 first modes are the translations */
            for (size_t i=3;i<n;i++){
                int ka = (int) ( sqrt(deig[i]) / vib->resdos ) + 1;
                if (ka > vib->pandos+1 || ka < 0) {
                    pErrorVar("vib : out of bound in dostab %zu %d %d %f (increase omegamax)\n",i,ka,vib->pandos+1,deig[i]);
                    exit(1);
                }
                dostab[ka]++;
                dostabtot[ka]++;
            }
            dostab[0]=3;
            dostabtot[0]+=3;
            if (ionode) {
                for (int i=0;i<nbin;i++){
                    fprintf(fdos,"%16.8f%16.8f%16.8f\n", i*vib->resdos,
                            dostab[i]   /(3.0*nion*vib->resdos),
                            dostabtot[i]/(3.0*nion*vib->resdos*(ic+1)));
                }
                fprintf(fdos,"\n\n");
            }
            io_node printf("dos ok\n");
            if (ionode && vib->lwrite_vectff) {
                /* eigenvector im is the column im of hess (row major) */
                for (size_t im=0;im<n;im++){
                    for (size_t ja=0;ja<nion;ja++){
                        double dx=hess[ja*n+im], dy=hess[(nion+ja)*n+im], dz=hess[(2*nion+ja)*n+im];
                        fprintf(fvect,"%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f%16.8f\n",
                                ions[ja].rx,ions[ja].ry,dx,dy,
                                ions[ja].ry,ions[ja].rz,dy,dz,
                                ions[ja].rx,ions[ja].rz,dx,dz,deig[im]);
                    }
                    fprintf(fvect,"\n\n");
                }
            }
        }

        if (vib->vibcalc==2) {
            /* band : nkphon points from ks to kf (units of the reciprocal
               lattice of the conventional cell : x ncell) */
            FILE* fk = NULL;
            if (ionode) fk=fopen("DOSKFF","w");
            io_node printf("path %s generated\n",vib->path);
            int m = 3*nt;
            double complex* D = malloc(m*m*sizeof(*D));
            double* w = malloc(m*sizeof(*w));
            for (int ik=0;ik<vib->nkphon;ik++){
                double f[3];
                for (int a=0;a<3;a++) f[a] = vib->ks[a] + ik*(vib->kf[a]-vib->ks[a])/(vib->nkphon-1);
                double kc[3];
                for (int a=0;a<3;a++)
                    kc[a] = 2.0*PI*vib->ncell*( f[0]*simuCell->B[0][a] + f[1]*simuCell->B[1][a] + f[2]*simuCell->B[2][a] );
                dyn_matrix_k(simu, ions, types, pairs, npairs, kc[0], kc[1], kc[2], nt, D);
                lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR,'N','U',m,D,m,w);
                if (info != 0) { pErrorVar("vib band : zheev info = %d\n",(int) info); exit(1); }
                if (ionode) {
                    fprintf(fk,"%7d%12.4f%12.4f%12.4f",ik+1,f[0],f[1],f[2]);
                    for (int a=0;a<m;a++) fprintf(fk,"%18.6f",(w[a]<0.0)?-sqrt(-w[a]):sqrt(w[a]));
                    fprintf(fk,"\n");
                }
            }
            free(D); free(w);
            if (ionode) fclose(fk);
            io_node printf("band ok\n");
        }

        if (vib->vibcalc==1) {
            /* dos from a (nkphon+1)^3 mesh of the reciprocal cell (x ncell) */
            int nkp = vib->nkphon;
            nk = (size_t)(nkp+1)*(nkp+1)*(nkp+1);
            io_node printf("generate k-points : %zu\n",nk);
            int m = 3*nt;
            #pragma omp parallel
            {
                double complex* D = malloc(m*m*sizeof(*D));
                double* w = malloc(m*sizeof(*w));
                long (*loc)[3*NTYPEMAX+1] = calloc(nbin,sizeof(*loc));
                #pragma omp for schedule(dynamic,64)
                for (size_t ik=0;ik<nk;ik++){
                    int nx = ik / ((nkp+1)*(nkp+1));
                    int ny = (ik / (nkp+1)) % (nkp+1);
                    int nz = ik % (nkp+1);
                    double f[3] = { (double) nx/nkp, (double) ny/nkp, (double) nz/nkp };
                    double kc[3];
                    for (int a=0;a<3;a++)
                        kc[a] = 2.0*PI*vib->ncell*( f[0]*simuCell->B[0][a] + f[1]*simuCell->B[1][a] + f[2]*simuCell->B[2][a] );
                    dyn_matrix_k(simu, ions, types, pairs, npairs, kc[0], kc[1], kc[2], nt, D);
                    if (LAPACKE_zheev(LAPACK_ROW_MAJOR,'N','U',m,D,m,w) != 0) {
                        fprintf(stderr,"ERROR : vib dos : zheev failed\n");
                        exit(1);
                    }
                    for (int a=0;a<m;a++){
                        if (w[a] < 0.0) continue;
                        int ka = (int) ( sqrt(w[a]) / vib->resdos ) + 1;
                        if (ka > vib->pandos+1) {
                            fprintf(stderr,"ERROR : vib dos : out of bound (increase omegamax) %f\n",sqrt(w[a]));
                            exit(1);
                        }
                        loc[ka][0]++;
                        loc[ka][a+1]++;
                    }
                }
                #pragma omp critical
                {
                    for (int i=0;i<nbin;i++) for (int a=0;a<=m;a++) dostabk[i][a]+=loc[i][a];
                }
                free(D); free(w); free(loc);
            }
        }
        free(pairs);
    }
    fclosep(ionode,fp);

    if (vib->vibcalc==1 && ionode) {
        FILE* fk=fopen("DOSKFF","w");
        for (int i=0;i<nbin;i++){
            fprintf(fk,"%16.8f",i*vib->resdos);
            for (int a=0;a<=3*nt;a++) fprintf(fk,"%16.8f",dostabk[i][a]/(3.0*nt*nk*vib->resdos*vib->nconf));
            fprintf(fk,"\n");
        }
        fprintf(fk,"\n\n");
        fclose(fk);
        printf("dos (k) ok\n");
    }
    if (ionode && lplain) { fclose(feig); fclose(fdos); fclose(fvect); }
    /* modes of the last configuration */
    if (vib->vibcalc==4) generate_modes(ionode, simu, simuCell, ions, types, vib, deig, hess);
    if (vib->vibcalc==3) fvibcalc(ionode, simu, vib);
    free(hess); free(deig); free(dostab); free(dostabtot); free(dostabk);
}
