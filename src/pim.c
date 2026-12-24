#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <lapacke.h>
#include "control.h"
#include "constants.h"
#include "mathff.h"
#include "coulombic.h"
#include "cell.h"
#include "ewald.h"
#include "field.h"
#include "pim.h"

#ifdef DEBUG
    #define DEBUG_SCF
    #define DEBUG_DIPOLE
    #define DEBUG_EFIELD_SCF_PIM
    #define DEBUG_ASPC
    #define DEBUG_INNER_KO
    #define DEBUG_INDUCED_MOMENT
#endif

/******************************************************************************/
/* SCF kO algo                                                                */
/* by Kirill Okhotnikov  somewhere in 2014                                    */
/* the main idea is to perform most of calculation in real space (ewal_dir)   */
/* as the electric dipole are shorter ranged copare to charges                */
/******************************************************************************/
void momentpola_scf_kO_precond(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                   PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol)
{

#ifdef DEBUG_SCF
    printf("inside momentpola_scf_kO_precond \n");
#endif
    int it;
    int iscf;
    double rmsd;
    double (*ef)[3];
    double (*ef_stat)[3];
    double (*ef_ind)[3];
    double (*f_ind)[3];
    double (*dmu_ind)[3];
    double u_coul_stat,u_coul_ind;
    double u_coul_pol;
    ef=malloc(simu->nion*sizeof(*ef));
    ef_stat=malloc(simu->nion*sizeof(*ef_stat));
    ef_ind=malloc(simu->nion*sizeof(*ef_ind));
    f_ind=malloc(simu->nion*sizeof(*f_ind));
    dmu_ind=malloc(simu->nion*sizeof(*dmu_ind));
    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            ef[ia][i]=0.0;
            ef_stat[ia][i]=0.0;
            ef_ind[ia][i]=0.0;
            f_ind[ia][i]=0.0;
            dmu_ind[ia][i]=0.0;
        }
    }

    /* static electric field from
     * charges+dipoles+quadrupoles
     * and damping
    */
                                                                           //          forces stress    ef    efg   dir   rec  inpim  update_sf
    multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_stat, ef_stat, false,  false,  true, false, true, true, false, true);

    /* first electric field is static */
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
            ef[ia][i]=ef_stat[ia][i];
            f_ind[ia][i]=ef_stat[ia][i];
        }
    }
    /* SCF LOOP */
    iscf=0;
    rmsd=DBL_MAX;
    if ( ( ionode) && ( iopnode(md->istep,md->npas,md->nprint) ) ) {
        printf("  -----------------------------------------------------------\n");
        printf("                 PIM :     self consistent (kOv1)            \n");
        printf("  -----------------------------------------------------------\n");
        printf("        iter          u_pol          u_coul            rmsd  \n");
        printf("  -----------------------------------------------------------\n");
    }

    double uupol=0.0;
    while ( ( (iscf<pim->max_scf_pim_iter) && (rmsd>pim->conv_tol_ind))  || (iscf<pim->min_scf_pim_iter) ) {

        /* predictor */
        /* as in mdff (moment_from_pola_scf_kO_v1) : in MD, the first
         * iteration starts from the dipoles extrapolated from the previous
         * steps (ASPC predictor) */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions, types, pim, md, mu_ind,ef,1);
        }
        else {
            induced_moment_inner_kO(true,simu, simuCell, ions, types, field, thermo,pim, md, dmu_ind, f_ind);
            for (int ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++){
                    mu_ind[ia][i] += dmu_ind[ia][i];
                }
            }
        }
        uupol=get_upol(simu,ions,mu_ind);

        /* induced electric field from only induced dipoles */
        /* quadia -> quad_ind if induce electric field gradient is wanted  */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                ions[ia].muia[i]=mu_ind[ia][i];
            }
        }
        bool lqch_=field->coul->lqch;
        bool ldip_=field->coul->ldip;
        bool lqua_=field->coul->lqua;
        bool ldmp_=field->coul->ldmp;
        field->coul->lqch=false;
        field->coul->ldip=true;
        field->coul->lqua=false;
        field->coul->ldmp=false;
                                                                //                       forces stress    ef    efg   dir   rec  inpim  update_sf
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_ind, ef_ind, false,  false,  true, false, true, true, true, false);
        field->coul->lqch=lqch_;
        field->coul->ldip=ldip_;
        field->coul->lqua=lqua_;
        field->coul->ldmp=ldmp_;
        /* ef = ef_stat + ef_ind */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                ef[ia][i] = ef_stat[ia][i] + ef_ind[ia][i];
            }                                             
        }
        for (int ia=0;ia<simu->nion;ia++){
            ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
        }
        u_coul_pol = u_coul_stat - u_coul_ind;

        /* corrector */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions, types, pim, md, mu_ind,ef,2);
        }

        rmsd=get_rmsd_mu(simu->nion, ions,types, mu_ind, ef);
        /* kO */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                it = ions[ia].typia;
                if (!types[it].lpolar) continue;
                f_ind[ia][i] = ef[ia][i] - mu_ind[ia][i]*ions[ia].invepolia[i][i];
            }
        }
        /* kO */
        if ( ( ionode ) && ( iopnode(md->istep,md->npas, md->nprint ) ) )  {
            printf("  scf: %5d  "FORMAT_EE(3)"\n",iscf+1,uupol*COUL_UNIT,u_coul_pol*COUL_UNIT,rmsd);
        }
        iscf+=1;
    }

    //store induced dipole at t
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].dipia_ind[0][i]=mu_ind[ia][i];
        }
    }
    if ( ( ionode ) && ( iopnode(md->istep,md->npas,md->nprint ) ) )  {
        putchar('\n');
        if (rmsd>pim->conv_tol_ind) printf("  WARNING : scf NOT converged after %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        else printf("  scf converged in %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        putchar('\n');
#ifdef DEBUG_ASPC
        printf("  ASPC scf dipia_ind ");
        for (int k=0;k<pim->extrapolate_order;k++){
            printf("%e ",ions[0].dipia_ind[k][0]);
        }
        printf("-> mu_ind %e\n",mu_ind[0][0]);
#endif
    }
    write_dipff(ionode, "DIPFF", "w", simu, simuCell, types, ions);
    *upol=uupol*COUL_UNIT;
    free(ef);
    free(ef_stat);
    free(ef_ind);
    free(f_ind);
    free(dmu_ind);

}
void find_min(Global* simu, Ion* ions, IonType* types, double (*ef0)[3], double (*ef1)[3],double (*mu0)[3], double (*mu1)[3]);
/******************************************************************************/
/* SCF kO precond + linmin (mdff : moment_from_pola_scf_kO_precond_linmin,    */
/* old name scf_kO_v2) : the preconditioned step of scf_kO_precond followed   */
/* by a line minimisation of the residual between two iterations             */
/******************************************************************************/
void momentpola_scf_kO_precond_linmin(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                   PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol)
{

#ifdef DEBUG_SCF
    printf("inside momentpola_scf_kO_precond_linmin \n");
#endif
    int it;
    int iscf;
    double rmsd;
    double (*ef)[3];
    double (*ef_stat)[3];
    double (*ef_ind)[3];
    double (*f_ind)[3];
    double (*dmu_ind)[3];
    double (*f_ind_prev)[3]; /* residual of the previous iteration (after line minimisation) */
    double (*gmin)[3];       /* residual at the minimum along the line                    */
    double (*mu_prev)[3];    /* dipoles of the previous iteration                        */
    double (*dmin)[3];       /* step of the dipoles to the minimum                       */
    double (*zerovec)[3];
    double u_coul_stat,u_coul_ind;
    double u_coul_pol;
    ef=malloc(simu->nion*sizeof(*ef));
    ef_stat=malloc(simu->nion*sizeof(*ef_stat));
    ef_ind=malloc(simu->nion*sizeof(*ef_ind));
    f_ind=malloc(simu->nion*sizeof(*f_ind));
    dmu_ind=malloc(simu->nion*sizeof(*dmu_ind));
    f_ind_prev=malloc(simu->nion*sizeof(*f_ind_prev));
    gmin=malloc(simu->nion*sizeof(*gmin));
    mu_prev=malloc(simu->nion*sizeof(*mu_prev));
    dmin=malloc(simu->nion*sizeof(*dmin));
    zerovec=malloc(simu->nion*sizeof(*zerovec));
    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            ef[ia][i]=0.0;
            ef_stat[ia][i]=0.0;
            ef_ind[ia][i]=0.0;
            f_ind[ia][i]=0.0;
            dmu_ind[ia][i]=0.0;
            f_ind_prev[ia][i]=0.0;
            gmin[ia][i]=0.0;
            mu_prev[ia][i]=0.0;
            dmin[ia][i]=0.0;
            zerovec[ia][i]=0.0;
        }
    }

    /* static electric field from
     * charges+dipoles+quadrupoles
     * and damping
    */
                                                                           //          forces stress    ef    efg   dir   rec  inpim  update_sf
    multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_stat, ef_stat, false,  false,  true, false, true, true, false, true);

    /* first electric field is static */
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
            ef[ia][i]=ef_stat[ia][i];
            f_ind[ia][i]=ef_stat[ia][i];
        }
    }
    /* SCF LOOP */
    iscf=0;
    rmsd=DBL_MAX;
    if ( ( ionode) && ( iopnode(md->istep,md->npas,md->nprint) ) ) {
        printf("  -----------------------------------------------------------\n");
        printf("                 PIM :  self consistent (kO precond linmin)  \n");
        printf("  -----------------------------------------------------------\n");
        printf("        iter          u_pol          u_coul            rmsd  \n");
        printf("  -----------------------------------------------------------\n");
    }

    double uupol=0.0;
    while ( ( (iscf<pim->max_scf_pim_iter) && (rmsd>pim->conv_tol_ind))  || (iscf<pim->min_scf_pim_iter) ) {

        /* predictor */
        /* as in mdff (moment_from_pola_scf_kO_v1) : in MD, the first
         * iteration starts from the dipoles extrapolated from the previous
         * steps (ASPC predictor) */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions, types, pim, md, mu_ind,ef,1);
        }
        else {
            /* preconditioned step from the residual : the residual at the
             * minimum of the line search from the third iteration on */
            induced_moment_inner_kO(true,simu, simuCell, ions, types, field, thermo,pim, md, dmu_ind, (iscf < 2) ? f_ind : gmin);
            for (int ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++){
                    mu_ind[ia][i] += dmu_ind[ia][i];
                }
            }
        }
        uupol=get_upol(simu,ions,mu_ind);

        /* induced electric field from only induced dipoles */
        /* quadia -> quad_ind if induce electric field gradient is wanted  */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                ions[ia].muia[i]=mu_ind[ia][i];
            }
        }
        bool lqch_=field->coul->lqch;
        bool ldip_=field->coul->ldip;
        bool lqua_=field->coul->lqua;
        bool ldmp_=field->coul->ldmp;
        field->coul->lqch=false;
        field->coul->ldip=true;
        field->coul->lqua=false;
        field->coul->ldmp=false;
                                                                //                       forces stress    ef    efg   dir   rec  inpim  update_sf
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_ind, ef_ind, false,  false,  true, false, true, true, true, false);
        field->coul->lqch=lqch_;
        field->coul->ldip=ldip_;
        field->coul->lqua=lqua_;
        field->coul->ldmp=ldmp_;
        /* ef = ef_stat + ef_ind */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                ef[ia][i] = ef_stat[ia][i] + ef_ind[ia][i];
            }                                             
        }
        for (int ia=0;ia<simu->nion;ia++){
            ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
        }
        u_coul_pol = u_coul_stat - u_coul_ind;

        /* corrector */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions, types, pim, md, mu_ind,ef,2);
        }

        /* kO */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                it = ions[ia].typia;
                if (!types[it].lpolar) continue;
                f_ind[ia][i] = ef[ia][i] - mu_ind[ia][i]*ions[ia].invepolia[i][i];
            }
        }
        /* line minimisation between the previous and the current dipoles :
         * the residual is linear in mu, its minimum along mu_prev -> mu_ind is
         * gmin = g0 + a (g1 - g0), a = - g0.g0 / g0.(g1 - g0) (mdff find_min) */
        if ( iscf ) {
            for (int ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++){
                    gmin[ia][i]=f_ind_prev[ia][i];
                    dmin[ia][i]=mu_prev[ia][i];
                }
            }
            find_min(simu, ions, types, gmin, f_ind, dmin, mu_ind);
            for (int ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++){
                    mu_ind[ia][i] = mu_prev[ia][i] + dmin[ia][i];
                }
            }
            rmsd=get_rmsd_mu(simu->nion, ions, types, zerovec, gmin);
        }
        /* save previous */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                mu_prev[ia][i]    = mu_ind[ia][i];
                f_ind_prev[ia][i] = gmin[ia][i];
            }
        }
        if ( ( ionode ) && ( iopnode(md->istep,md->npas, md->nprint ) ) )  {
            printf("  scf: %5d  "FORMAT_EE(3)"\n",iscf+1,uupol*COUL_UNIT,u_coul_pol*COUL_UNIT,rmsd);
        }
        iscf+=1;
    }

    //store induced dipole at t
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].dipia_ind[0][i]=mu_ind[ia][i];
        }
    }
    if ( ( ionode ) && ( iopnode(md->istep,md->npas,md->nprint ) ) )  {
        putchar('\n');
        if (rmsd>pim->conv_tol_ind) printf("  WARNING : scf NOT converged after %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        else printf("  scf converged in %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        putchar('\n');
#ifdef DEBUG_ASPC
        printf("  ASPC scf dipia_ind ");
        for (int k=0;k<pim->extrapolate_order;k++){
            printf("%e ",ions[0].dipia_ind[k][0]);
        }
        printf("-> mu_ind %e\n",mu_ind[0][0]);
#endif
    }
    write_dipff(ionode, "DIPFF", "w", simu, simuCell, types, ions);
    /* u_pol of the final dipoles (mu_ind is changed by the minimisation) */
    uupol=get_upol(simu,ions,mu_ind);
    *upol=uupol*COUL_UNIT;
    free(ef);
    free(ef_stat);
    free(ef_ind);
    free(f_ind);
    free(dmu_ind);
    free(f_ind_prev);
    free(gmin);
    free(mu_prev);
    free(dmin);
    free(zerovec);

}
/******************************************************************************/
/* SCF kO v4_1 (mdff : moment_from_pola_scf_kO_v4 with find_min_ex)           */
/* the induced dipoles of all the iterations span a Krylov space : at each    */
/* iteration mu_ind is the combination of the previous ones that minimises    */
/* | sum_i b_i F_i - E_stat |^2  with  F = mu/alpha - E_ind(mu)               */
/******************************************************************************/
static double dot_nion3(size_t nion, double (*a)[3], double (*b)[3]){
    double d=0.0;
    for (size_t ia=0;ia<nion;ia++) for (int i=0;i<3;i++) d+=a[ia][i]*b[ia][i];
    return d;
}

static void find_min_ex(size_t nion, double (*f_ind)[3], double (*mu_ind)[3],
                        double (*f_h)[3], double (*mu_h)[3], int iscf, double (*ef_stat)[3]){
    /* iscf : number of the current iteration (1, 2, ...) */
    for (size_t ia=0;ia<nion;ia++){
        for (int i=0;i<3;i++){
            f_h [(iscf-1)*nion+ia][i]=f_ind[ia][i];
            mu_h[(iscf-1)*nion+ia][i]=mu_ind[ia][i];
        }
    }
    if (iscf==1) return;
    double* A=malloc(iscf*iscf*sizeof(*A));
    double* b=malloc(iscf*sizeof(*b));
    lapack_int* ipiv=malloc(iscf*sizeof(*ipiv));
    for (int j=0;j<iscf;j++){
        for (int i=j;i<iscf;i++){
            A[i*iscf+j]=dot_nion3(nion,&f_h[i*nion],&f_h[j*nion]);
            A[j*iscf+i]=A[i*iscf+j];
        }
        b[j]=dot_nion3(nion,ef_stat,&f_h[j*nion]);
    }
    lapack_int info=LAPACKE_dgesv(LAPACK_ROW_MAJOR,iscf,1,A,iscf,ipiv,b,1);
    if (info>0) printf("DGESV trouble\n");
    for (size_t ia=0;ia<nion;ia++){
        for (int i=0;i<3;i++){
            double t=0.0, m=0.0;
            for (int k=0;k<iscf;k++){
                t+=b[k]*f_h [k*nion+ia][i];
                m+=b[k]*mu_h[k*nion+ia][i];
            }
            mu_ind[ia][i]=m;
            f_ind[ia][i]=-ef_stat[ia][i]+t;
        }
    }
    free(A); free(b); free(ipiv);
}

/* scf_kO_linmin (mdff : old scf_kO_v4_2) : fixed point step, then line          */
/* minimisation of the residual F = mu/alpha - E(mu) between the last two         */
/* iterates (find_min). Both share the loop of moment_from_pola_scf_kO_history.   */
static void momentpola_scf_kO_history(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol, bool linmin);

void momentpola_scf_kO_subspace(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol)
{
    momentpola_scf_kO_history(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, upol, false);
}

void momentpola_scf_kO_linmin(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol)
{
    momentpola_scf_kO_history(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, upol, true);
}

static void momentpola_scf_kO_history(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                       PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol, bool linmin)
{
    size_t nion=simu->nion;
    int it, iscf;
    double rmsd;
    double (*ef)[3]=calloc(nion,sizeof(*ef));
    double (*ef_stat)[3]=calloc(nion,sizeof(*ef_stat));
    double (*ef_ind)[3]=calloc(nion,sizeof(*ef_ind));
    double (*f_ind)[3]=calloc(nion,sizeof(*f_ind));
    int nh = (pim->max_scf_pim_iter > pim->min_scf_pim_iter) ? pim->max_scf_pim_iter : pim->min_scf_pim_iter;
    /* subspace : all the iterates ; linmin : the previous one only */
    size_t nslot = linmin ? 1 : (size_t) nh;
    double (*f_h)[3]=calloc(nslot*nion,sizeof(*f_h));
    double (*mu_h)[3]=calloc(nslot*nion,sizeof(*mu_h));
    double (*g)[3]=calloc(nion,sizeof(*g));
    double (*d)[3]=calloc(nion,sizeof(*d));
    double u_coul_stat,u_coul_ind,u_coul_pol;

    /* static electric field from charges+dipoles+quadrupoles and damping */
                                                                           //          forces stress    ef    efg   dir   rec  inpim  update_sf
    multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_stat, ef_stat, false,  false,  true, false, true, true, false, true);
    for (size_t ia=0;ia<nion;ia++){
        ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
        for (int i=0;i<3;i++) ef[ia][i]=ef_stat[ia][i];
    }
    iscf=0;
    rmsd=DBL_MAX;
    if ( ( ionode) && ( iopnode(md->istep,md->npas,md->nprint) ) ) {
        printf("  -----------------------------------------------------------\n");
        printf("                 PIM :     self consistent (%s)          \n", linmin ? "kO_linmin" : "kO_subspace");
        printf("  -----------------------------------------------------------\n");
        printf("        iter          u_pol          u_coul            rmsd  \n");
        printf("  -----------------------------------------------------------\n");
    }
    double uupol=0.0;
    while ( ( (iscf<pim->max_scf_pim_iter) && (rmsd>pim->conv_tol_ind))  || (iscf<pim->min_scf_pim_iter) ) {

        bool first_md = ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ;
        if ( first_md ) {
            /* predictor (ASPC) */
            extrapolate_dipole_aspc(true,nion, ions, types, pim, md, mu_ind,ef,1);
            bool allzero=true;
            for (size_t ia=0;ia<nion;ia++) for (int i=0;i<3;i++) if (mu_ind[ia][i]!=0.0) allzero=false;
            if (allzero) induced_moment(nion, ions, types, mu_ind, ef);
        }
        else {
            induced_moment(nion, ions, types, mu_ind, ef);
        }
        uupol=get_upol(simu,ions,mu_ind);

        /* induced electric field from only induced dipoles */
        for (size_t ia=0;ia<nion;ia++){
            for (int i=0;i<3;i++) ions[ia].muia[i]=mu_ind[ia][i];
        }
        bool lqch_=field->coul->lqch;
        bool ldip_=field->coul->ldip;
        bool lqua_=field->coul->lqua;
        bool ldmp_=field->coul->ldmp;
        field->coul->lqch=false;
        field->coul->ldip=true;
        field->coul->lqua=false;
        field->coul->ldmp=false;
                                                                //                       forces stress    ef    efg   dir   rec  inpim  update_sf
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_ind, ef_ind, false,  false,  true, false, true, true, true, false);
        field->coul->lqch=lqch_;
        field->coul->ldip=ldip_;
        field->coul->lqua=lqua_;
        field->coul->ldmp=ldmp_;
        for (size_t ia=0;ia<nion;ia++){
            ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
            for (int i=0;i<3;i++) ef[ia][i] = ef_stat[ia][i] + ef_ind[ia][i];
        }
        u_coul_pol = u_coul_stat - u_coul_ind;

        /* subspace : F = mu/alpha - E_ind ; linmin : F = mu/alpha - E (polarizable ions only) */
        for (size_t ia=0;ia<nion;ia++){
            it = ions[ia].typia;
            for (int i=0;i<3;i++){
                double e = linmin ? ef[ia][i] : ef_ind[ia][i];
                f_ind[ia][i] = types[it].lpolar ? mu_ind[ia][i]*ions[ia].invepolia[i][i] - e : 0.0;
            }
        }
        if (linmin) {
            /* line minimisation between the previous iterate (f_h, mu_h) and the current one */
            if (iscf > 0) {
                for (size_t ia=0;ia<nion;ia++) for (int i=0;i<3;i++) { g[ia][i]=f_h[ia][i]; d[ia][i]=mu_h[ia][i]; }
                find_min(simu, ions, types, g, f_ind, d, mu_ind);   /* g -> F at the minimum, d -> step */
                for (size_t ia=0;ia<nion;ia++) for (int i=0;i<3;i++) {
                    f_ind[ia][i]  = g[ia][i];
                    mu_ind[ia][i] = mu_h[ia][i] + d[ia][i];
                }
            }
            for (size_t ia=0;ia<nion;ia++) for (int i=0;i<3;i++) { f_h[ia][i]=f_ind[ia][i]; mu_h[ia][i]=mu_ind[ia][i]; }
        }
        else find_min_ex(nion, f_ind, mu_ind, f_h, mu_h, iscf+1, ef_stat);
        for (size_t ia=0;ia<nion;ia++){
            it = ions[ia].typia;
            if (!types[it].lpolar) continue;
            for (int i=0;i<3;i++){
                ef[ia][i] = - f_ind[ia][i] + mu_ind[ia][i]*ions[ia].invepolia[i][i];
            }
        }
        /* corrector (ASPC) */
        if ( first_md ) {
            extrapolate_dipole_aspc(true,nion, ions, types, pim, md, mu_ind,ef,2);
        }
        rmsd=get_rmsd_mu(nion, ions,types, mu_ind, ef);
        if ( ( ionode ) && ( iopnode(md->istep,md->npas, md->nprint ) ) )  {
            printf("  scf: %5d  "FORMAT_EE(3)"\n",iscf+1,uupol*COUL_UNIT,u_coul_pol*COUL_UNIT,rmsd);
        }
        iscf+=1;
        if (iscf>=nh) break;
    }

    //store induced dipole at t
    for (size_t ia=0;ia<nion;ia++){
        for (int i=0;i<3;i++) ions[ia].dipia_ind[0][i]=mu_ind[ia][i];
    }
    if ( ( ionode ) && ( iopnode(md->istep,md->npas,md->nprint ) ) )  {
        putchar('\n');
        if (rmsd>pim->conv_tol_ind) printf("  WARNING : scf NOT converged after %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        else printf("  scf converged in %d iterations, rmsd "FORMAT_EE(1)"\n",iscf,rmsd);
        putchar('\n');
    }
    write_dipff(ionode, "DIPFF", "w", simu, simuCell, types, ions);
    /* u_pol of the final dipoles (mu_ind is changed by the minimisation) */
    uupol=get_upol(simu,ions,mu_ind);
    *upol=uupol*COUL_UNIT;
    free(ef); free(ef_stat); free(ef_ind); free(f_ind); free(f_h); free(mu_h); free(g); free(d);
}
/******************************************************************************/
/* get induced electric dipole from real part sum only                        */
/* author : kO                                                                */
/******************************************************************************/
void induced_moment_inner_kO(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, PIMInfo* pim, MDInfo* md,
                             double (*mu_ind)[3], double (*ef_ext)[3])
{
    int iscf_inner;
    double rmsd_inner,rmsd_ext;
    double alphaES_save;
    iscf_inner=0;
    rmsd_inner=DBL_MAX;
    alphaES_save = field->ewald->alphaES;
    double (*mu_prev)[3],(*zerovec)[3],(*ef_tot)[3],(*ef_ind)[3];
    double udummy;
    mu_prev=malloc(simu->nion*sizeof(*mu_prev));
    zerovec=malloc(simu->nion*sizeof(*zerovec));
    ef_tot=malloc(simu->nion*sizeof(*ef_tot));
    ef_ind=malloc(simu->nion*sizeof(*ef_ind));
    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            mu_prev[ia][i]=0.0;
            zerovec[ia][i]=0.0;
            ef_tot[ia][i]=ef_ext[ia][i];
            ef_ind[ia][i]=0.0;
        }
    }

    rmsd_ext=get_rmsd_mu(simu->nion, ions,types, zerovec, ef_tot);
    induced_moment(simu->nion, ions, types, mu_ind, ef_tot);

    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            mu_ind[ia][i]*=pim->omegakO;
        }
    }
    field->ewald->alphaES = 0.01;
    /* inner loop */
    while ((iscf_inner <=30) && (rmsd_inner > 0.1*rmsd_ext) ) 
    {
        iscf_inner+=1;
        /* alpha is reduced for the short-range dipole-dipole interaction
         only real part is calculated in the inner loop*/

        for(int ia=0;ia<simu->nion;ia++){
            for(int i=0;i<3;i++){
                mu_prev[ia][i]=mu_ind[ia][i];
            }
        }
        /* induced electric field from only induced dipoles */
        /* quadia -> quad_ind if induce electric field gradient is wanted  */
        //save some coul info
        bool lqch_=field->coul->lqch;
        bool ldip_=field->coul->ldip;
        bool lqua_=field->coul->lqua;
        bool ldmp_=field->coul->ldmp;
        field->coul->lqch=false;
        field->coul->ldip=true;
        field->coul->lqua=false;
        field->coul->ldmp=false;
        double* save_qia=malloc(simu->nion*sizeof(*save_qia));
        for(int ia=0;ia<simu->nion;ia++){
            save_qia[ia]=ions[ia].qia;
            ions[ia].qia=0.0;
            for (int i=0;i<3;i++){
                ions[ia].muia[i]=mu_ind[ia][i];
            }
        }
                                                            //                       forces stress    ef    efg   dir   rec  inpim  update_sf
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &udummy, ef_ind, false,  false,  true, false, true, false, true, false);
        for(int ia=0;ia<simu->nion;ia++){
            ions[ia].qia=save_qia[ia];
        }
        free(save_qia);
        field->coul->lqch=lqch_;
        field->coul->ldip=ldip_;
        field->coul->lqua=lqua_;
        field->coul->ldmp=ldmp_;

        for(int ia=0;ia<simu->nion;ia++){
            for(int i=0;i<3;i++){
                ef_tot[ia][i] = ef_ext[ia][i] + ef_ind[ia][i];
            }
        }

        rmsd_inner=get_rmsd_mu(simu->nion, ions,types, mu_ind, ef_tot);
        induced_moment(simu->nion, ions, types, mu_ind, ef_tot);
        for(int ia=0;ia<simu->nion;ia++){
            for(int i=0;i<3;i++){
                mu_ind[ia][i]= (1-pim->omegakO)*mu_prev[ia][i] + pim->omegakO*mu_ind[ia][i] ;
            }
        }
    }
#ifdef DEBUG_INNER_KO
    if ( ( ionode ) && ( iopnode(md->istep,md->npas,md->nprint ) ) )  {
        printf("  inner converged in %d steps     rmsd_inner = %15.8e \n",iscf_inner,rmsd_inner);
    }
#endif
    /* restore alphaES */
    field->ewald->alphaES= alphaES_save;;

    free(mu_prev);
    free(zerovec);
    free(ef_tot);
    free(ef_ind);
}

/*****************************************************************************/
void find_min(Global* simu, Ion* ions, IonType* types, double (*ef0)[3], double (*ef1)[3],double (*mu0)[3], double (*mu1)[3])
{ 
    int it;
    double alpha;
    double ef0sq;         // ef0^2
    double ef0ef1mef0;    // ef0*(ef1-ef0)
    ef0sq=0.0;
    ef0ef1mef0=0.0;
    for(int ia=0;ia<simu->nion;ia++){
        it=ions[ia].typia;
        if (!types[it].lpolar) continue;
        for (int i=0;i<3;i++){
            ef0sq      += ef0[ia][i] * ef0[ia][i];
            ef0ef1mef0 += ef0[ia][i] * (ef1[ia][i] - ef0[ia][i]) ;
        }
    }
    // alpha = - ef0^2 / ( ef0 ( ef0 - ef1 ) )
    alpha = - ef0sq / ef0ef1mef0 ;
    if ( fabs(ef0ef1mef0) < 1e-10) alpha = 1.0;

    for(int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ef0[ia][i] +=   alpha * ( ef1[ia][i] - ef0[ia][i] );
            mu0[ia][i]  =   alpha * ( mu1[ia][i] - mu0[ia][i] ); 
        }
    }
}

/*****************************************************************************
     ---------------------------------------------------------------
          u_pol = 1/ ( 2 alpha  ) * | mu_ind | ^ 2
     ---------------------------------------------------------------
     note on units :
        [ poldipia  ] = A ^ 3
        [ mu_ind ] = e A
        [ u_pol  ] = e^2 / A ! electrostatic internal energy
*****************************************************************************/
double get_upol(Global* simu, Ion* ions, double (*mu)[3]){
    double upol=0.0;
    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            for(int j=0;j<3;j++){
                upol+= mu[ia][i]*ions[ia].invepolia[i][j]*mu[ia][j];
#ifdef NON_DIAGONAL_POLIA
                if ( fabs(polia[ia][i][j]) > 1e-12 ) {
                   printf("test invepolia %e\n",1.0/polia[ia][i][j]);
                    upol+= mu[ia][i]*(1.0/polia[ia][i][j])*mu[ia][j];
                }
#endif
            }
        }
    }
    return upol*0.5;
}

/******************************************************************************/
/* simple implementation of the self consistent algorithm :                   */
/*
 * Main Goal is to get induced electric field self consistently               */
/* Step 1 : Get the electrostatic field (ef_stat)
 *          from static charges and dipoles                                   */
/* Step 2 : Get the induced electric dipole (mu_ind) (self consistent)
 *          from electric field ef (ef=ef_stat) for the first iteration       */
/* Step 3 : Get the induced electric field (ef_ind) from induced
 *          electric dipole only
 * Step 4 : Calculate ef = ef_stat + ef_ind                                   */
/* Step 5 : if not converged go to Step 2                                     */
/*                                                                            */
/******************************************************************************/
void momentpolaSCF(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, 
                   PIMInfo* pim, MDInfo* md, double (*mu_ind)[3],double *upol){

#ifdef DEBUG_SCF
    printf("inside momentpolaSCF \n");
#endif
    int iscf;
    double rmsd;
    double (*ef)[3];
    double (*ef_stat)[3];
    double (*ef_ind)[3];
    double u_coul_stat,u_coul_ind;
    double u_coul_pol;
    ef     =malloc(simu->nion*sizeof(*ef));
    ef_stat=malloc(simu->nion*sizeof(*ef_stat));
    ef_ind =malloc(simu->nion*sizeof(*ef_ind));
    for(int ia=0;ia<simu->nion;ia++){
        for(int i=0;i<3;i++){
            ef     [ia][i]=0.0;
            ef_stat[ia][i]=0.0;
            ef_ind [ia][i]=0.0;
        }
    }
    /* static electric field from
     * charges+dipoles+quadrupoles
     * and damping
    */
    multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_stat, ef_stat, false,  false,  true, false, true, true, false, true);

#ifdef DEBUG_SCF
    for (int ia=0;ia<simu->nion;ia++){
        printf("after first multipole_ES in momentpolaSCF %lf\n",ef_stat[ia][0]);
    }
#endif

    /* first electric field is static */
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ef[ia][i]=ef_stat[ia][i];
        }
    }
    /* SCF LOOP */
    iscf=0;
    rmsd=DBL_MAX;
    if ( iopnode(md->istep,md->npas,md->nprint) ) {
        printf("  -----------------------------------------------------------\n");
        printf("                 PIM :     self consistent                   \n");
        printf("  -----------------------------------------------------------\n");
        printf("        iter          u_pol          u_coul            rmsd  \n");
        printf("  -----------------------------------------------------------\n");
    }
    double uupol=0.0;
    while ( ( (iscf<pim->max_scf_pim_iter) && (rmsd>pim->conv_tol_ind))  || (iscf<pim->min_scf_pim_iter) ) {

        for (int ia=0;ia<simu->nion;ia++){
            for (size_t k=0;k<3;k++){
                mu_ind[ia][k]=0.0;
                ef_ind[ia][k]=0.0;
            }
        }
        /* predictor */
        /* first iteration : dipoles extrapolated from previous MD steps (ASPC) */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions, types, pim, md, mu_ind,ef,1);
        }
        else {
            induced_moment(simu->nion, ions, types, mu_ind, ef);
        }
        // polarizabilty energy
        uupol=get_upol(simu,ions,mu_ind);

        /* induced electric field from only induced dipoles */
        //save some coul info
        CoulInfo savecoul;
        copyCoulInfo(*field->coul,&savecoul);
        updateCoulInfo(field->coul, false, true, false, field->coul->ldmp, false );
        double* save_qia=malloc(simu->nion*sizeof(*save_qia));
        for(int ia=0;ia<simu->nion;ia++){
            save_qia[ia]=ions[ia].qia;
            ions[ia].qia=0.0;
            /* quadia -> quad_ind if induce electric field gradient is wanted  */
            for (int i=0;i<3;i++){
                ions[ia].muia[i]=mu_ind[ia][i];
            }
        }
                                                                //                       forces stress    ef    efg   dir   rec  inpim  update_sf
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &u_coul_ind, ef_ind, false,  false,  true, false, true, true, true, true);

        copyCoulInfo(savecoul,field->coul);
        for(int ia=0;ia<simu->nion;ia++){
            ions[ia].qia=save_qia[ia];
        }
        free(save_qia);


        /* ef = ef_stat + ef_ind */
        for (int ia=0;ia<simu->nion;ia++){
            for (int i=0;i<3;i++){
                ef[ia][i] = ef_stat[ia][i] + ef_ind[ia][i];
            }
        }
#ifdef DEBUG_EFIELD_SCF_PIM
#define SAMPLE 1
        for(size_t ia=0;ia<SAMPLE;ia++){
            printf("%d ef_stat : ",iscf);
            for (size_t k=0;k<3;k++){
                printf(FORMAT_EE(1),ef_stat[ia][k]);
            }
            printf(" ef_ind : ");
            for (size_t k=0;k<3;k++){
                printf(FORMAT_EE(1),ef_ind[ia][k]);
            }
            printf(" ef : ");
            for (size_t k=0;k<3;k++){
                printf(FORMAT_EE(1),ef[ia][k]);
            }
            putchar('\n');
        }
#endif
        u_coul_pol = u_coul_stat - u_coul_ind;
        /* corrector */
        if ( ( ! iscf ) && simu->lmd && pim->algo_extrapolate_dipole == 1 ) {
            extrapolate_dipole_aspc(true,simu->nion, ions,types,pim,md,mu_ind,ef,2);
        }
        // stop criteria
        rmsd=get_rmsd_mu(simu->nion, ions,types, mu_ind, ef);

        if ( iopnode(md->istep,md->npas,md->nprint ) )  {
            printf("  scf: %5d  "FORMAT_EE(3)"\n",iscf+1,uupol*COUL_UNIT,u_coul_pol*COUL_UNIT,rmsd);
        }
        iscf+=1;
    } /* iscf */
    //store induced dipole at t
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].dipia_ind[0][i]=mu_ind[ia][i];
        }
    }
    if ( iopnode(md->istep,md->npas,md->nprint ) )  {
        putchar('\n');
        if (rmsd>pim->conv_tol_ind) printf("  WARNING : scf NOT converged after %d iterations, rmsd %e\n",iscf,rmsd);
        else printf("  scf converged in %d iterations, rmsd %e\n",iscf,rmsd);
        putchar('\n');
#ifdef DEBUG_ASPC
        printf("  ASPC scf dipia_ind ");
        for (int k=0;k<pim->extrapolate_order;k++){
            printf("%e ",ions[0].dipia_ind[k][0]);
        }
        printf("-> mu_ind %e\n",mu_ind[0][0]);
#endif
    }

    write_dipff(ionode, "DIPFF", "w", simu, simuCell, types, ions);
    *upol=uupol*COUL_UNIT;
    free(ef);
    free(ef_stat);
    free(ef_ind);

}

/******************************************************************************/
/*  order of extrapolation is k+1 of Kolafa original derivation.              */
/*  zero order is simply the previous step                                    */
/*  if key == 1 => predictor                                                  */
/*  if key == 2 => corrector                                                  */
/******************************************************************************/
void extrapolate_dipole_aspc(bool ionode, size_t nion, Ion* ions, IonType* types, PIMInfo* pim, MDInfo* md, double (*mu_ind)[3] , double (*ef)[3], int key ){

    double B_ASPC[MAX_EXTRAPOLATE_ORDER+1], W_ASPC;
    int ext_ord;

    double (*mu_save)[3];
    mu_save=malloc(nion*sizeof(*mu_save));

    // switch to lower order of extrapolation
    // if time step is not large enough to store previous dipoles steps
    // after a restart, the dipoles of the previous steps are known
    int istep = md->istep + md->istep_offset;
    if ( istep >= pim->extrapolate_order+1 ) {
        ext_ord = pim->extrapolate_order;
    }
    else {
        if ( ! istep ) { //if istep > 0
            ext_ord = 0;
        }
        else {
          ext_ord = istep - 1;
        }
    }
    switch (ext_ord) {
        default:
            pError("value of aspc extrapolation order not available should be 0<= extrapolate_order <= 5\n");
            exit(-1);
            break;
        case 0:
            B_ASPC[0] = 1.0;
            W_ASPC    = 0.0;
            break;
        case 1:
            B_ASPC[0] =  2.0;
            B_ASPC[1] = -1.0;
            W_ASPC    =  2.0/3.0;
            break;
        case 2:
            B_ASPC[0] =  2.5;
            B_ASPC[1] = -2.0;
            B_ASPC[2] =  0.5;
            W_ASPC    =  0.6;
            break;
        case 3:
            B_ASPC[0] =  2.8;
            B_ASPC[1] = -2.8;
            B_ASPC[2] =  1.2;
            B_ASPC[3] = -0.2;
            W_ASPC    =  4.0/7.0;
            break;
        case 4:
            B_ASPC[0] =  3.0;
            B_ASPC[1] = -24.0/7.0;
            B_ASPC[2] =  27.0/14.0;
            B_ASPC[3] = -4.0/7.0;
            B_ASPC[4] =  1.0/14.0;
            W_ASPC    =  5.0/9.0;
            break;
        case 5 :
            B_ASPC[0] =  22.0/7.0;
            B_ASPC[1] = -55.0/14.0;
            B_ASPC[2] =  55.0/21.0;
            B_ASPC[3] = -22.0/21.0;
            B_ASPC[4] =  5.0/21.0;
            B_ASPC[5] = -1.0/42.0;
            W_ASPC    =  6.0/11.0;
            break;
    }

    /* predictor */
    if (key == 1) {

        for (int ia=0;ia<nion;ia++){
            for (int i=0;i<3;i++){
                mu_ind[ia][i]=0.0;
            }
            for (int k=0;k<ext_ord+1;k++){
                for (int i=0;i<3;i++){
                    mu_ind[ia][i]+=B_ASPC[k]*ions[ia].dipia_ind[k][i];
                }
            //    if (!ia) printf("inside predictor %d %lf %lf\n",k,ions[ia].dipia_ind[k][0],mu_ind[k][0]);
            }
        }
        /* shift the history: dipia_ind has MAX_EXTRAPOLATE_ORDER+1 slots,
         * never write past the last one (as in mdff20) */
        int kshift = ext_ord;
        if (kshift < pim->extrapolate_order) kshift += 1;
        for (int ia=0;ia<nion;ia++){
            for (int k=kshift;k>0;k--){
                for (int i=0;i<3;i++){
                    ions[ia].dipia_ind[k][i]=ions[ia].dipia_ind[k-1][i];
                }
            }
        }
    }

    /* corrector */
    if (key == 2) {
        /* -------------------------*/
        /* save induced moment      */
        for (int ia=0;ia<nion;ia++){
            for (int i=0;i<3;i++){
                mu_save[ia][i] = mu_ind[ia][i];
            }
        }
        /* -------------------------*/
        induced_moment(nion, ions, types, mu_ind, ef);
        /* -------------------------*/
        /* correction mu_ind = W mu_ind + (1-W) mu_prev */
        for (int ia=0;ia<nion;ia++){
            for (int i=0;i<3;i++){
                mu_ind[ia][i] = mu_ind[ia][i]*W_ASPC + (1.0 - W_ASPC)*mu_save[ia][i];
            }
        }
    }

    free(mu_save);

}

/******************************************************************************/
/* Root mean square deviation :                                               */
/*          mu = alpha E                                                      */
/*      rmsd = sqrt ((mu/alpha -E)^2/ npol )                                  */
/******************************************************************************/
double get_rmsd_mu(size_t nion, Ion* ions, IonType* types, double (*mu)[3], double (*ef)[3]){

    double rmsd=0.0;
    int npol=0;
    int it;

    for (int ia=0;ia<nion;ia++){
        it = ions[ia].typia;
        if (!types[it].lpolar) continue;
        npol += 1;
        for (int i=0;i<3;i++){
            if (ions[ia].polia[i][i] != 0.0 ){
                rmsd+= (mu[ia][i] / ions[ia].polia[i][i] - ef[ia][i])*
                       (mu[ia][i] / ions[ia].polia[i][i] - ef[ia][i]);
            }
        }
    }
    return sqrt(rmsd/(double)npol);
}

/******************************************************************************/
/* this subroutine calculates the induced moment from the total electric
   field and the polarizability tensor
   Basically used in the SCF loop to get induced_moment.

   \f$ \mu_{i,\alpha} =  p_{i,\alpha,\beta} * E_{i,\beta} \f$

   in  : ef electric field vector define at ion position
   out : mu_ind induced electric dipole define at ion position
   polia is the polarizability tensor
 ******************************************************************************/
void induced_moment(size_t nion, Ion* ions, IonType* types, double (*mu_ind)[3], double (*ef)[3]){

    int it;
    /*
    ---------------------------------------------------------------
    \mu_{i,\alpha} =  alpha_{i,\alpha,\beta} * E_{i,\beta}
    ---------------------------------------------------------------
    note on units :
    everything are in internal units :
        [ Efield ] = e / A^2
        [ polia  ] = A ^ 3
        [ mu_ind ] = e A
    ---------------------------------------------------------------
    */
    for (int ia=0;ia<nion;ia++){
        it = ions[ia].typia;
        if (!types[it].lpolar) continue;
        for (int i=0;i<3;i++){
            mu_ind[ia][i]=0.0;
            for (int j=0;j<3;j++){
                mu_ind[ia][i] += ions[ia].polia[j][i]*ef[ia][j];
            }
        }
    }
#ifdef DEBUG_INDUCED_MOMENT
    printf("debug : induced mu_ind "FORMAT_EE(5)"\n",mu_ind[0][0],
                                                    ions[0].polia[0][0],
                                                    ions[0].polia[1][0],
                                                    ions[0].polia[2][0],ef[0][0]);
#endif
}

/******************************************************************************/
void info_pim(bool ionode, PIMInfo* pim){
    if (ionode) {
        printlabel(true, "PIM info");
        switch (pim->algo) {
            case 0 :
                printf("scf : fixed point mu = alpha E(mu)\n");
                putchar('\n');
                printf("minimum nb iterations : %d\n",pim->min_scf_pim_iter);
                printf("maximum nb iterations : %d\n",pim->max_scf_pim_iter);
                break;
            case 1 :
                printf("scf_kO_precond : residual corrected by an inner loop on the short-range\n");
                printf("                 dipole field (Kirill Okhotnikov, 2014), as mdff\n");
                printf("minimum nb iterations : %d\n",pim->min_scf_pim_iter);
                printf("maximum nb iterations : %d\n",pim->max_scf_pim_iter);
                printf("omegakO               : %e\n",pim->omegakO);

                break;
            case 5 :
                printf("scf_kO_precond_linmin : scf_kO_precond step + line minimisation of the\n");
                printf("                        residual (Kirill Okhotnikov, 2014), as mdff\n");
                printf("minimum nb iterations : %d\n",pim->min_scf_pim_iter);
                printf("maximum nb iterations : %d\n",pim->max_scf_pim_iter);
                printf("omegakO               : %e\n",pim->omegakO);
                break;
            case 6 :
                printf("scf_kO_linmin : fixed point step + line minimisation of the residual\n");
                printf("                between the last two iterates (Kirill Okhotnikov, 2014), as mdff\n");
                printf("minimum nb iterations : %d\n",pim->min_scf_pim_iter);
                printf("maximum nb iterations : %d\n",pim->max_scf_pim_iter);
                break;
            case 2 :
                printf("scf_kO_subspace : minimal residual in the subspace of all previous\n");
                printf("                  iterates (Kirill Okhotnikov, 2014), as mdff\n");
                printf("minimum nb iterations : %d\n",pim->min_scf_pim_iter);
                printf("maximum nb iterations : %d\n",pim->max_scf_pim_iter);
                break;
        }
        switch (pim->algo_extrapolate_dipole) {
            case 0 :
                printf("polynomial extrapolation\n");
                break;
            case 1 :
                printf("ASPC (Always Stable Predictor Corrector) extrapolation\n");
                putchar('\n');
                printf("extrapolate order : %d\n",pim->extrapolate_order);
                break;
        }
        printf("convergence tolerance : %e\n",pim->conv_tol_ind);
    }
}


/******************************************************************************/
void init_pim(bool ionode, char* filename, PIMInfo* pim){

    // default values
    //allwd_algo
    for (size_t k=0;k<SIZE_ALLOWED_PIM;k++){
        strcpy_allwd(k,pim->allwd_algo[k],PIM);
    }
    //allwd_algo_extrapolate_dipole
    for (size_t k=0;k<SIZE_ALLOWED_EXTRAPOLATE_DIPOLE;k++){
        strcpy_allwd(k,pim->allwd_algo_extrapolate_dipole[k],EXTRAPOLATE_DIPOLE);
    }
    // same defaults as mdff (Fortran, pim_default_tag)
    pim->algo                    = 0;    // scf
    pim->omegakO                 = 0.7;
    pim->conv_tol_ind            = 1e-6;
    pim->min_scf_pim_iter        = 3;
    pim->max_scf_pim_iter        = 100;
    pim->extrapolate_order       = 0;
    pim->algo_extrapolate_dipole = 1;    // aspc
    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double(ionode,fp,buffer,"omegakO",&pim->omegakO);
        read_double(ionode,fp,buffer,"conv_tol_ind",&pim->conv_tol_ind);
        read_int(ionode,fp,buffer,"extrapolate_order",&pim->extrapolate_order);
        read_int(ionode,fp,buffer,"min_scf_pim_iter",&pim->min_scf_pim_iter);
        read_int(ionode,fp,buffer,"max_scf_pim_iter",&pim->max_scf_pim_iter);
        read_string(ionode,fp,buffer,"algo_pim",&pim->algo, PIM);
        read_string(ionode,fp,buffer,"algo_extrapolate_dipole",&pim->algo_extrapolate_dipole, EXTRAPOLATE_DIPOLE);
        //algo_pim scf_kO_precond
        //omegakO 0.7
        //conv_tol_ind  1e-6
        //algo_extrapolate_dipole aspc
        //extrapolate_order 2
        //min_scf_pim_iter 10
        //max_scf_pim_iter 100
    }
    fclosep(ionode,fp);
    /* old names of the kO algorithms (Kirill Okhotnikov, 2014) */
    if (pim->algo == 3 || pim->algo == 4) {
        const char* oldn[2]={"scfkO","scfkOv4"};
        const char* newn[2]={"scf_kO_precond","scf_kO_subspace"};
        if ( ionode ) printf("WARNING : algo_pim %s is an old name, use %s\n",oldn[pim->algo-3],newn[pim->algo-3]);
        pim->algo -= 2;
    }
    /* scf_kO_precond_linmin_aspc (mdff, removed there) : same as scf_kO_precond_linmin,
       the ASPC extrapolation is set by algo_extrapolate_dipole */
    if (pim->algo == 7) {
        if ( ionode ) printf("WARNING : algo_pim scf_kO_precond_linmin_aspc is an old name, use scf_kO_precond_linmin\n");
        pim->algo = 5;
    }
    if (pim->extrapolate_order>MAX_EXTRAPOLATE_ORDER) {
        if ( ionode ) printf("WARNING : extrapolate_order (PIM) will be changed according to MAX_EXTRAPOLATE_ORDER value\n");
        if ( ionode ) printf("extapolate_order %d -> %d \n",pim->extrapolate_order,MAX_EXTRAPOLATE_ORDER);
        pim->extrapolate_order=5;
    }
    info_pim(ionode,pim);
}
/******************************************************************************/
void get_dipoles_from_pola(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo, PIMInfo* pim, MDInfo* md, double *upol , bool* cata){

#ifdef DEBUG_DIPOLE
    printf("inside get_dipoles\n");
#endif
    // save current forces
    double *fx_s,*fy_s,*fz_s;
    fx_s=malloc(simu->nion*sizeof(*fx_s));
    fy_s=malloc(simu->nion*sizeof(*fy_s));
    fz_s=malloc(simu->nion*sizeof(*fz_s));
    for (int ia=0;ia<simu->nion;ia++){
        fx_s[ia]=ions[ia].fx;
        fy_s[ia]=ions[ia].fy;
        fz_s[ia]=ions[ia].fz;
    }
    // allocate and set to zero
    double (*mu_ind)[3];
    mu_ind=malloc(simu->nion*sizeof(*mu_ind));
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            mu_ind[ia][i]=0.0;
        }
    }
    // the static electric field computed at the start of the SCF loop must
    // only see the permanent dipoles: muia still holds the total dipoles
    // (static + induced) of the previous MD step, reset it to dipia.
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].muia[i]=ions[ia].dipia[i];
        }
    }
    //pim algo !
    switch (pim->algo) {
        case 0 :
            momentpolaSCF(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, &thermo->u_pol);
            break;
        case 1 :
            momentpola_scf_kO_precond(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, &thermo->u_pol);
            break;
        case 2 :
            momentpola_scf_kO_subspace(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, &thermo->u_pol);
            break;
        case 5 :
            momentpola_scf_kO_precond_linmin(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, &thermo->u_pol);
            break;
        case 6 :
            momentpola_scf_kO_linmin(ionode, simu, simuCell, ions, types, field, thermo, pim, md, mu_ind, &thermo->u_pol);
            break;
    }
    // induced dipoles + static dipoles 
    double sum2_dipole[3]={0.0,0.0,0.0};
    double sum_dipole[3]={0.0,0.0,0.0};
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ions[ia].muia[i] = ions[ia].dipia[i] + mu_ind[ia][i];
            sum2_dipole[i]+=mu_ind[ia][i]*mu_ind[ia][i];
            sum_dipole[i]+=mu_ind[ia][i];
        }
    }
/*    printf("  sum DIPOLE : ");
    for (int i=0;i<3;i++){
        printf(FORMAT_FF(1),sum_dipole[i]);
    }
    putchar('\n');
    printf("  norm : "FORMAT_FF(1)"\n",sqrt(norm(sum_dipole)));
    printf("  sum2 DIPOLE : ");
    for (int i=0;i<3;i++){
        printf(FORMAT_FF(1),sum2_dipole[i]);
    }
    putchar('\n');
    printf("  norm : "FORMAT_FF(1)"\n",sqrt(norm(sum2_dipole)));
*/
    //restore current forces
    for (int ia=0;ia<simu->nion;ia++){
        ions[ia].fx=fx_s[ia];
        ions[ia].fy=fy_s[ia];
        ions[ia].fz=fz_s[ia];
    }
    //if ( sqrt(norm(sum2_dipole) > 10) ) *cata=true; 
    free(mu_ind);
    free(fx_s);
    free(fy_s);
    free(fz_s);
#ifdef DEBUG_DIPOLE
    printf("out of get_dipoles\n");
#endif
}


/******************************************************************************/
/* dipoles from the centres of maximally localised Wannier functions          */
/* (as moment_from_WFc of mdff) : the type of the centres has lwfc = -1 ; an  */
/* ion of a type with lwfc = n > 0 must have n centres within rcut_wfc :      */
/*      mu_i = -2 e sum_w ( r_w - r_i )   (two electrons per centre)          */
/* mu is set for every ion (zero for the others) ; DIPWFC if lwrite_dip_wfc   */
/******************************************************************************/
void moment_from_wfc(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, CoulInfo* coul, double (*mu)[3])
{
    size_t nion=simu->nion;
    double cutsq=coul->rcut_wfc*coul->rcut_wfc;
    double *sx=malloc(nion*sizeof(*sx));
    double *sy=malloc(nion*sizeof(*sy));
    double *sz=malloc(nion*sizeof(*sz));
    for (size_t ia=0;ia<nion;ia++){
        sx[ia]=ions[ia].rx; sy[ia]=ions[ia].ry; sz[ia]=ions[ia].rz;
        kardir(&sx[ia],&sy[ia],&sz[ia],simuCell->B);
        for (int i=0;i<3;i++) mu[ia][i]=0.0;
    }
    for (size_t ia=0;ia<nion;ia++){
        int nwfc=types[ions[ia].typia].lwfc;
        if (nwfc<=0) continue;
        int count=0;
        for (size_t ja=0;ja<nion;ja++){
            if (types[ions[ja].typia].lwfc>=0) continue;
            double rxij=sx[ja]-sx[ia], ryij=sy[ja]-sy[ia], rzij=sz[ja]-sz[ia];
            pbc(&rxij,&ryij,&rzij,simuCell->A);
            if (rxij*rxij+ryij*ryij+rzij*rzij < cutsq) {
                count++;
                mu[ia][0]+=rxij; mu[ia][1]+=ryij; mu[ia][2]+=rzij;
            }
        }
        if (count!=nwfc) {
            if (ionode) printf("ERROR in moment_from_wfc : ion %zu (%s) has %d Wannier centres within rcut_wfc = %.4f A, %d expected\n",
                               ia+1,ions[ia].atypia,count,coul->rcut_wfc,nwfc);
            exit(-1);
        }
        for (int i=0;i<3;i++) mu[ia][i]*=-2.0;
    }
    if ( ionode && coul->lwrite_dip_wfc ) {
        FILE* fp=fopen("DIPWFC","w");
        for (size_t ia=0;ia<nion;ia++){
            if (types[ions[ia].typia].lwfc<0) continue;
            fprintf(fp,"%-3s%16.8E%16.8E%16.8E\n",ions[ia].atypia,mu[ia][0],mu[ia][1],mu[ia][2]);
        }
        fclose(fp);
    }
    free(sx); free(sy); free(sz);
}
