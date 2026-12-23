#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "constants.h"
#include "coulombic.h"
#include "global.h"
#include "config.h"
#include "field.h"
#include "tensors.h"
#include "global.h"
#include "cell.h"
#include "verlet.h"
#include "ewald.h"
#include "timing.h"
#include "io.h"
#include "control.h"
#include "mathff.h"
#include "kspace.h"
#include "thermo.h"
#include "tt_damp.h"

#ifdef DEBUG
    #define DEBUG_EWALD
    #define DEBUG_EWALD_DIR
    #define DEBUG_EWALD_REC
    #define DEBUG_EWALD_DIR_DIPOLE
    #define DEBUG_EWALD_DIR_QUADRIPOLE
    #define DEBUG_EWALD_DIR_COUNT
    #define DEBUG_EWALD_REC_COUNT
    #define DEBUG_EWALD_DIR_PIM_COUNT
    #define DEBUG_EWALD_REC_PIM_COUNT
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_EWALD
    #define DEBUG_EWALD_DIR_
    #define DEBUG_EWALD_DIR_DIPOLE
    #define DEBUG_EWALD_DIR_QUADRIPOLE
    #define DEBUG_EWALD_DIR_COUNT
    #define DEBUG_EWALD_REC_COUNT
    #define DEBUG_EWALD_DIR_PIM_COUNT
    #define DEBUG_EWALD_REC_PIM_COUNT
    #define DEBUG_EWALD_STRESS
    #define DEBUG_EWALD_DIST
#endif
//    #define DEBUG_EWALD_DIR
//    #define DEBUG_EWALD_REC

/******************************************************************************/
void init_ewald(bool ionode, char* filename, Global* simu, Cell* simuCell, EwaldInfo* ewald){
    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    // same defaults as mdff, except alphaES and kES : they have to be given without lautoES
    ewald->lsurf=false;
    ewald->lautoES=false;
    ewald->epsw=1e-6;
    ewald->alphaES=0.0;
    for (int k=0;k<3;k++) ewald->kES[k]=0;
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_bool  (ionode,fp,buffer,"lsurf",&ewald->lsurf);
        read_bool  (ionode,fp,buffer,"lautoES",&ewald->lautoES);
        read_double(ionode,fp,buffer,"alphaES",&ewald->alphaES);
        read_double(ionode,fp,buffer,"epsw",&ewald->epsw);
        read_ints  (ionode,fp,buffer,"kES", ewald->kES, 3);
    }
    fclosep(ionode,fp);

    if (ewald->lautoES) {
        set_autoES(ionode, simu, simuCell, ewald);
    } else {
        if ( ( ! ewald->alphaES ) || ( (!ewald->kES[0]) && (!ewald->kES[1]) && (!ewald->kES[2]) ) ) {
            pError("Ewald sum : give lautoES true, or alphaES and kES\n");
            exit(1);
        }
    }
    ewald->km=malloc(sizeof(Kmesh));
    init_kspace(simu,simuCell,ewald->km,ewald->alphaES,ewald->kES);
    info_ewald(ewald,simu,simuCell);

}

/******************************************************************************/
void free_ewald(EwaldInfo* ewald){
    free_kspace(ewald->km);
    free(ewald->km);
}


/******************************************************************************/
void info_ewald(EwaldInfo* ewald,Global* simu, Cell* simuCell){
    if (ewald->lautoES) {
            printf("ewald summation parameters (from espw) \n");
    }
    else
    {
        printf("ewald summation parameters ( from input file )\n");
    }
    printf("alpha                            = %f\n",ewald->alphaES);
    printf("kmax                             = ");
    for(int k=0;k<3;k++){
        printf("%d ",ewald->kES[k]);
    }
    putchar('\n');
    printf("cutlongrange                     = %f\n",simu->cutlongrange);
    if (ewald->lautoES) {
        printf("relative error (user defined)    : "FORMAT_ee(1)"\n",ewald->epsw);
    } else {
        double alpha2=ewald->alphaES*ewald->alphaES;
        double kmax2;
        double ereci[3];
        for(int k=0;k<3;k++){
            kmax2=PI*ewald->kES[k]/simuCell->Anorm[k]/ewald->alphaES;
            kmax2=kmax2*kmax2;
            ereci[k]=exp(-kmax2)/kmax2*(sqrt(ewald->kES[k])/ewald->alphaES/simuCell->Anorm[k]/simuCell->Anorm[k]);
        }
        double ereal=exp(-alpha2*simu->cutlrsq)/alpha2/simu->cutlrsq*sqrt(simu->cutlongrange/simuCell->Omega*0.5);
        printf("relative error in real space       with alphaES from input :"FORMAT_ff(1)"\n",ereal);
        printf("relative error in reciprocal space with alphaES from input :"FORMAT_ff(3)"\n",ereci[0],ereci[1],ereci[2]);
    }
    putchar('\n');
    
}

/******************************************************************************/
void set_autoES(bool ionode, Global* simu, Cell* simuCell, EwaldInfo* ewald){

    double rcut;
    double eps;
    double tol,alpha,tol1;

    rcut =  0.5 * dmin_arr(simuCell->w,3);
    if ( simu->cutlongrange > rcut ) {
        if ( ionode ) printf("WARNING : cutlongrange will be changed according to Cell->W[]\n");
        if ( ionode ) printf("cutlongrange %lf -> %lf \n",simu->cutlongrange,rcut);
        simu->cutlongrange=rcut;
    }
    eps=dmin(fabs(ewald->epsw),0.5);
    tol=sqrt(fabs(log(eps*simu->cutlongrange)));
    alpha=sqrt(fabs(log(eps*simu->cutlongrange*tol)))/simu->cutlongrange;
    tol1=sqrt(-log(eps*simu->cutlongrange*(2.0*tol*alpha)*(2.0*tol*alpha)));
    ewald->alphaES = alpha;
    for(int k=0;k<3;k++){
        ewald->kES[k]=(int) nint(0.25+simuCell->Anorm[k]*alpha*tol1/PI);
    }

}

/******************************************************************************/
/* Ewald Summation */
void multipole_ES(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, ThermoInfo* thermo,
                  double* u_coul, double (*ef)[3],
                  bool do_forces, bool do_stress, bool do_ef, bool do_efg , bool do_dir, bool do_rec , bool inpim, bool update_sf ){

    EwaldInfo* ewald=field->ewald;
#ifdef DEBUG_EWALD
    printf("inside multipole_ES\n");
#endif
    double (*efg)[3][3];
    efg=malloc(simu->nion*sizeof(*efg));
    double u_dir, u_rec;
    double (*ef_dir)[3], (*ef_rec)[3], (*ef_self)[3];
    double (*efg_dir)[3][3], (*efg_rec)[3][3], (*efg_self)[3][3];
    double *fx_dir, *fy_dir, *fz_dir;
    double *fx_rec, *fy_rec, *fz_rec;
    double tau_dir[3][3],tau_rec[3][3];


    if ( do_dir ) {
    //    statime(18);
        u_dir=0.0;
        /*************************************************************/
        /*                DIRECT SPACE                               */
        /*************************************************************/
        for (int i=0;i<3;i++){
            for (int j=0;j<3;j++){
                tau_dir[i][j]=0.0;
            }
        }
        ef_dir=malloc(simu->nion*sizeof(*ef_dir));
        efg_dir=malloc(simu->nion*sizeof(*efg_dir));
        fx_dir=malloc(simu->nion*sizeof(*fx_dir));
        fy_dir=malloc(simu->nion*sizeof(*fy_dir));
        fz_dir=malloc(simu->nion*sizeof(*fz_dir));
        for (int ia=0;ia<simu->nion;ia++){
            fx_dir[ia]=0.0;
            fy_dir[ia]=0.0;
            fz_dir[ia]=0.0;
            for (int i=0;i<3;i++){
                ef_dir[ia][i]=0.0;
                for (int j=0;j<3;j++){
                    efg_dir[ia][i][j]=0.0;
                }
            }
        }
        start_timer(simu->timers,COUL_DIR);
        multipole_ES_dir(simu,simuCell,ions,types,field, 
                         &u_dir, ef_dir, efg_dir, fx_dir, fy_dir, fz_dir, tau_dir, 
                         do_forces, do_stress, do_ef, do_efg);
        mesure_time(simu->timers,COUL_DIR);

#ifdef DEBUG_EWALD_DIR
        for (int i=0;i<3;i++){
            printf("ef_dir  %f\n",ef_dir[0][i]);
            printf("ef_dir  %f\n",ef_dir[1][i]);
            printf("\n");
        }
#endif
        //statime(19);
        if ( inpim ) {
            field->ewald->cc_multipole_ES_dir_pim+=1;
        }
        else {
            field->ewald->cc_multipole_ES_dir+=1;
        }
    } /* do DIR */

    /*************************************************************/
    /*                RECIPROCAL SPACE                           */
    /*************************************************************/
    if ( do_rec ) {
        for (size_t i=0;i<3;i++){
            for (size_t j=0;j<3;j++){
                tau_rec[i][j]=0.0;
            }
        }
        ef_rec=malloc(simu->nion*sizeof(*ef_rec));
        efg_rec=malloc(simu->nion*sizeof(*efg_rec));
        fx_rec=malloc(simu->nion*sizeof(*fx_rec));
        fy_rec=malloc(simu->nion*sizeof(*fy_rec));
        fz_rec=malloc(simu->nion*sizeof(*fz_rec));
        for (size_t ia=0;ia<simu->nion;ia++){
            fx_rec[ia]=0.0;
            fy_rec[ia]=0.0;
            fz_rec[ia]=0.0;
            for (size_t i=0;i<3;i++){
                ef_rec[ia][i]=0.0;
                for (size_t j=0;j<3;j++){
                    efg_rec[ia][i][j]=0.0;
                    }
            }
        }
        u_rec=0.0;
        start_timer(simu->timers,COUL_REC);
        multipole_ES_rec(simu, simuCell, ions, field,
                         &u_rec, ef_rec, efg_rec, fx_rec, fy_rec, fz_rec, tau_rec,
                         do_forces, do_stress, do_ef, do_efg);
        mesure_time(simu->timers,COUL_REC);
        if ( inpim ) {
            field->ewald->cc_multipole_ES_rec_pim+=1;
        }
        else {
            field->ewald->cc_multipole_ES_rec+=1;
        }

#ifdef DEBUG_EWALD_REC
        for (int i=0;i<3;i++){
            printf("ef_rec  %f\n",ef_rec[0][i]);
            printf("ef_rec  %f\n",ef_rec[1][i]);
            printf("\n");
        }
#endif
    } /* do REC */

    /*************************************************************/
    /*                SELF AND SURFACE                           */
    /*************************************************************/
    double alpha2;
    double q,qsq,musq,selfa,selfa2;
    double u_self_qq,u_self_dd,u_self;
    double u_surf;
    double qt[3];

    qsq=0.0;
    musq=0.0;
    qt[0]=0.0; qt[1]=0.0; qt[2]=0.0;
    for(size_t ia=0;ia<simu->nion;ia++){
        q=ions[ia].qia;
        qt[0]+=q*ions[ia].rx;
        qt[1]+=q*ions[ia].ry;  //surface contribution look at the original fortran version
        qt[2]+=q*ions[ia].rz;
        qsq  += q*q;
        musq += ions[ia].muia[0]*ions[ia].muia[0] + ions[ia].muia[1]*ions[ia].muia[1] + ions[ia].muia[2]*ions[ia].muia[2];
    }

    /* surface term (lsurf, as in mdff) : sphere of cells in vacuum instead of */
    /* a conducting medium. Total dipole M = sum q r + sum mu, Mq = sum q r     */
    /* u_surf = 2pi/3V |M|^2 , ef_surf = - 4pi/3V M (same at every ion)       */
    /* f_surf(i) = q_i ef_surf                                                */
    /* tau_surf = ( u_surf delta_ab - 4pi/3V sym(M_a Mq_b) ) / V              */
    /* (- dU/dstrain / V : r and V follow the strain, mu does not)            */
    double qmu[3]={0.0,0.0,0.0};
    u_surf = 0.0;
    /* k = 0 term of the reciprocal sum : only with do_rec (the direct-space
       only calls of the PIM preconditioners must not see it) */
    bool lsurf = field->ewald->lsurf && do_rec;
    /* charges and dipoles follow the lqch / ldip switches (the PIM loops
       switch the charges off to get the field of the induced dipoles) */
    double qs[3]={0.0,0.0,0.0};
    if (lsurf) {
        if ( field->coul->ldip ) {
            for(size_t ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++) qmu[i]+=ions[ia].muia[i];
            }
        }
        if ( field->coul->lqch ) {
            for (int i=0;i<3;i++) qs[i]=qt[i];
        }
        for (int i=0;i<3;i++) qmu[i]+=qs[i];
        u_surf = ( qmu[0]*qmu[0] + qmu[1]*qmu[1] + qmu[2]*qmu[2] ) * TPI * simuCell->inveOmega / 3.0;
    }
    alpha2 = ewald->alphaES * ewald->alphaES;
    selfa  = ewald->alphaES / SQRT_PI ;
    selfa2 = 2.0 * selfa * alpha2 / 3.0;
    u_self_qq = -selfa * qsq;
    u_self_dd = -selfa2 * musq;
    u_self = u_self_qq + u_self_dd;

    ef_self=malloc(simu->nion*sizeof(*ef_self));
    efg_self=malloc(simu->nion*sizeof(*efg_self));
    for (int ia=0;ia<simu->nion;ia++){
        for (int i=0;i<3;i++){
            ef_self[ia][i]= 2.0 * selfa2 *ions[ia].muia[i];
            efg_self[ia][i][i]=- 2.0 * selfa2 * ions[ia].qia;
            for (int j=0;j<3;j++){
                if (j!=i) efg_self[ia][i][j]=0.0;
            }
        }
    }
    /* ------------------------------------------ */
    /*  total quantities and electrostatic units  */
    /* ------------------------------------------ */
    /* electrostatic potential energy */
    *u_coul= (u_dir + u_rec + u_self + u_surf ) * COUL_UNIT;
    thermo->u_coul= *u_coul;

    for (int ia=0;ia<simu->nion;ia++){
        /* --------------------------*/
        /* electric field at ions    */
        /* --------------------------*/
        for (int i=0;i<3;i++){
            ef[ia][i] = ef_self[ia][i];
            if (lsurf) ef[ia][i] += - 2.0 * TPI * simuCell->inveOmega / 3.0 * qmu[i];
#ifdef DEBUG_EWALD
            printf("EF : %d %d self : %15.8e ",ia,i,ef_self[ia][i]);
#endif
            if ( do_dir ) {
                ef[ia][i] += ef_dir[ia][i];
#ifdef DEBUG_EWALD
                printf("dir: %15.8e ",ef_dir[ia][i]);
#endif
            }
            if ( do_rec ) {
                ef[ia][i] += ef_rec[ia][i];
#ifdef DEBUG_EWALD
                printf("rec: %15.8e ",ef_rec[ia][i]);
#endif
            }
#ifdef DEBUG_EWALD
                printf("tot: %15.8e \n",ef[ia][i]);
#endif
        /* ------------------------- */
        /* electric field gradient   */
        /* ------------------------- */
            for (size_t j=0;j<3;j++){
                efg[ia][i][j]=efg_self[ia][i][j];
                if ( do_dir ) {
                    efg[ia][i][j] += efg_dir[ia][i][j];
                }
                if ( do_rec ) {
                    efg[ia][i][j] += efg_rec[ia][i][j];
                }
                if ( do_efg ) ions[ia].efgia[i][j] = efg[ia][i][j];
            }
        }
        /* ---------------------------- */
        /*           forces             */
        /* ---------------------------- */
        if ( do_dir ) {
            ions[ia].fx += fx_dir[ia] * COUL_UNIT;
            ions[ia].fy += fy_dir[ia] * COUL_UNIT;
            ions[ia].fz += fz_dir[ia] * COUL_UNIT;
        }
        if ( do_rec ) {
            ions[ia].fx += fx_rec[ia] * COUL_UNIT;
            ions[ia].fy += fy_rec[ia] * COUL_UNIT;
            ions[ia].fz += fz_rec[ia] * COUL_UNIT;
        }
        if ( do_forces && lsurf ) {
            double fs = - 2.0 * TPI * simuCell->inveOmega / 3.0 * ions[ia].qia * COUL_UNIT;
            ions[ia].fx += fs * qmu[0];
            ions[ia].fy += fs * qmu[1];
            ions[ia].fz += fs * qmu[2];
        }
    }
    /* ---------------------------- */
    /*         stress tensor        */
    /* ---------------------------- */
    if ( do_stress ) {
        for (int i=0;i<3;i++){
            for (int j=0;j<3;j++){
                thermo->tau_coul[i][j]=0.0;
                if ( do_dir ) {
                    thermo->tau_coul[i][j] += tau_dir[i][j] * COUL_UNIT;
                }
                if ( do_rec ) {
                    thermo->tau_coul[i][j] += tau_rec[i][j] * COUL_UNIT;
                }
                if ( lsurf ) {
                    double ts = - 2.0 * TPI * simuCell->inveOmega / 3.0 * 0.5 * ( qmu[i]*qs[j] + qmu[j]*qs[i] );
                    if ( i == j ) ts += u_surf;
                    thermo->tau_coul[i][j] += ts * simuCell->inveOmegaPU * COUL_UNIT;
                }
            }
        }
    }

    thermo->pvir_coul=0.0;
    for (int i=0;i<3;i++){
        thermo->pvir_coul+= thermo->tau_coul[i][i] / 3.0 ;
    }
    /* tau_coul is already in GPa (inveOmegaPU), like tau_lj and tau_bmhftd:
     * no extra PRESS_UNIT factor (it left pvir_coul in eV/A^3) */

#ifdef DEBUG_EWALD
    putchar('\n');
    for (int ia=0;ia<simu->nion;ia++){
        printf("mu     "FORMAT_EE(3)"\n",ions[ia].muia[0],ions[ia].muia[1],ions[ia].muia[2]);
    }
        printf("u_self "FORMAT_EE(1)"\n",u_self*COUL_UNIT);
        printf("u_coul "FORMAT_EE(3)"\n",thermo->u_coul);
    if ( do_dir ) {
        printf("u_dir  "FORMAT_EE(1)"\n",u_dir*COUL_UNIT);
        printf("fx_dir "FORMAT_EE(3)"\n",fx_dir[0],fy_dir[0],fz_dir[0]);
        printf("ef_dir "FORMAT_EE(3)"\n",ef_dir[0][0],ef_dir[0][1],ef_dir[0][2]);
    }
    if ( do_rec ) {
        printf("u_rec  "FORMAT_EE(1)"\n",u_rec*COUL_UNIT);
        printf("fx_rec "FORMAT_EE(3)"\n",fx_rec[0],fx_rec[0],fx_rec[0]);
        printf("ef_rec "FORMAT_EE(3)"\n",ef_rec[0][0],ef_rec[0][1],ef_rec[0][2]);
        putchar('\n');
    }
#endif
#ifdef DEBUG_EWALD_STRESS
    if ( do_dir ) {
        print_tensor(ionode, "TAU_DIR", tau_dir, COUL_UNIT);
    }
    if ( do_rec ) {
        print_tensor(ionode, "TAU_REC", tau_rec, COUL_UNIT);
    }
    print_tensor(ionode, "TAU_COUL", thermo->tau_coul,1.0);
#endif

    //free(ef);
    free(efg);
    free(ef_self);
    free(efg_self);
    if ( do_dir ) {
        free(ef_dir);
        free(fx_dir);
        free(fy_dir);
        free(fz_dir);
        free(efg_dir);
    }
    if ( do_rec ) {
        free(ef_rec);
        free(efg_rec);
        free(fx_rec);
        free(fy_rec);
        free(fz_rec);
    }
#ifdef DEBUG_EWALD
    printf("outside multipole_ES\n");
#endif
}


/******************************************************************************/
/* Multipole expansion of the Ewald sum  in direct space                      */
void multipole_ES_dir(Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field,   
                      double *u_dir, double (*ef_dir)[3], double (*efg_dir)[3][3],
                      double *fx_dir, double *fy_dir, double *fz_dir , double tau_dir[3][3],
                      bool do_forces, bool do_stress, bool do_ef, bool do_efg){


    EwaldInfo* ewald=field->ewald;
    CoulInfo* coul=field->coul;
#ifdef DEBUG_EWALD_DIR
    printf("inside multipole_ES_dir\n");
#endif
    double rxi,ryi,rzi;
    double rij[3];
    double fij[3];
    TENSOR_RK0 T0;
    TENSOR_RK1 T1;
    TENSOR_RK2 T2;
    TENSOR_RK3 T3;
    TENSOR_RK4 T4;
    TENSOR_RK5 T5;
    double qi;
    double mui[3];
    //double thetai[3][3];
    double qj;
    double muj[3];
    //double thetaj[3][3];
    bool ldamp;
    bool qch_i,qch_j,qch_iOUj;
    bool dip_i,dip_j,dip_iETj,dip_iOUj;
    //bool qua_i,qua_j,qua_iOUj,qua_iETj;

    double expon;
    double qij;
    double d , d2 , d3  , d5 , d7, d9;
    double dm1 , dm3 , dm5  , dm7 , dm9, dm11;
    double F0, F1, F2, F3, F4, F5;
    double F1_dm3 ,F2_dm5 , F3_dm7 , F4_dm9, F5_dm11;

    // damping related
    double fdamp1,fdamp2,fdampdiff1,fdampdiff2;
    double F1d1, F2d1, F1d2, F2d2;
    double F2d1_dm5,F2d2_dm5,F1d1_dm3,F1d2_dm3;

    double uu = 0;
    int ia,j1,ja,jb,je,ita,jta;
    double ttau[3][3];
    for (int i=0;i<3;i++){
        mui[i]=0.0;
        muj[i]=0.0;
        for(int j=i;j<3;j++){
            ttau[i][j]=0.0;
            //thetai[i][j]=0.0;
            //thetaj[i][j]=0.0;
        }
    }
    bool lqchdiptask = coul->lqch && coul->ldip;

    //  few constants
    double alpha2, alpha3, alpha5, alpha7, alpha9;
    alpha2 = ewald->alphaES * ewald->alphaES;
    alpha3 = alpha2  * ewald->alphaES;
    alpha5 = alpha3  * alpha2;
    alpha7 = alpha5  * alpha2;
    alpha9 = alpha7  * alpha2;

    /***************************************
            cartesian to direct
     ***************************************/
    for(size_t ia=0; ia < simu->nion; ia++) {
    //    sumfx[ia]=0.0; sumfy[ia]=0.0; sumfz[ia]=0.0;
        kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    }


    #pragma omp parallel default(none) shared(simu,simuCell,field,ewald,coul,ions,types,\
            efg_dir,ef_dir,alpha2,alpha3,alpha5,alpha7,alpha9,\
          fx_dir,fy_dir,fz_dir,ttau,uu,do_forces,do_stress,do_ef,do_efg,lqchdiptask,stderr) \
    private(ita,jta,ia,j1,jb,je,ja,qi,qj,qij,mui,muj,rij,rxi,ryi,rzi,d2,qch_i,dip_i,qch_j,dip_j,\
            dip_iETj,dip_iOUj,qch_iOUj,d,d3,d5,d7,d9,dm1,dm3,dm5,dm7,dm9,dm11,T0,T1,T2,T3,T4,T5,\
            fdamp1,fdamp2,fdampdiff1,fdampdiff2,expon,F0,F1,F2,F3,F4,F5,F1d1,F2d1,F1d2,F2d2,\
            F1_dm3,F2_dm5,F3_dm7,F4_dm9,F5_dm11,ldamp,F2d1_dm5,F2d2_dm5,F1d1_dm3,F1d2_dm3,fij)
    {
        #pragma omp for reduction (+:uu,ttau,fx_dir[:simu->nion],fy_dir[:simu->nion],fz_dir[:simu->nion],\
                                   ef_dir[:simu->nion][:3],efg_dir[:simu->nion][:3][:3]) schedule(dynamic,16)
        for(ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
            rxi = ions[ia].rx;
            ryi = ions[ia].ry;
            rzi = ions[ia].rz;
            qi  = ions[ia].qia;
            qch_i= (qi == 0.0) ? false : true;
            dip_i=false;
            ita=ions[ia].typia;
            for(int i=0;i<3;i++){
                mui[i] = ions[ia].muia[i];
                if (mui[i] != 0.0) dip_i=true;
                //for(int j=0;j<3;j++){
                    //thetai[i][j] = ions[ia].quadia[i][j];
                    //if (thetai[i][j] != 0.0) qua_i=true;
                //}
            }
            if (simu->lverletList) {
                jb=field->verlet_coul->point[ia];
                je=field->verlet_coul->point[ia+1];
            }
            else{
                jb = 0;
                je = simu->nion;
            }

            for (j1=jb;j1<je;j1++) {
                if (simu->lverletList){
                    ja=field->verlet_coul->list[j1];
                }
                else{
                    ja=j1;
                }
                if ( ( (( ja <= ia ) && !simu->lverletList ) || (( ja == ia ) && simu->lverletList ) ) ) continue;

                qj  = ions[ja].qia;
                qch_j= (qj == 0.0) ? false : true;
                dip_j=false;
                jta=ions[ja].typia;
                for(int i=0;i<3;i++){
                    fij[i] = 0.0;
                    muj[i] = ions[ja].muia[i];
                    if (muj[i] != 0.0) dip_j=true;
                    //for(int j=0;j<3;j++){
                        //thetaj[i][j] = ions[ja].quadia[i][j];
                        //if (thetaj[i][j] != 0.0) qua_j=true;
                    //}
                }
                qij    = qi * qj ;
                rij[0] = rxi - ions[ja].rx;
                rij[1] = ryi - ions[ja].ry;
                rij[2] = rzi - ions[ja].rz;
                pbc(&rij[0],&rij[1],&rij[2],simuCell->A);
                d2 = rij[0]*rij[0] + rij[1]*rij[1] + rij[2]*rij[2];
#ifdef DEBUG_EWALD_DIST
                fprintf(stderr,"debug : ia %zu ja %zu d2 %e cut %e\n",ia,ja,d2,simu->cutlrsq);
#endif 
                if ( d2 > simu->cutlrsq ) continue ;
                qch_iOUj = qch_i || qch_j; /* the field at an uncharged ion needs the charge of the other one */
                //qch_iOUj = qch_i || qch_j;
                dip_iOUj = dip_i || dip_j;
                dip_iETj = dip_i && dip_j;
                //qua_iOUj = qua_i || qua_j;
                //qua_iETj = qua_i && qua_j;
                d    = sqrt(d2);
                d3   = d2 * d  ;
                d5   = d3 * d2 ;
                d7   = d5 * d2 ;
                d9   = d7 * d2 ;
                dm1  = 1.0 / d ;
                dm3  = dm1 / d2;
                dm5  = dm3 / d2;
                dm7  = dm5 / d2;
                dm9  = dm7 / d2;
                dm11 = dm9 / d2;

		// damping function
                ldamp = ( (types[ita].lpoldamping[ita][jta] || types[jta].lpoldamping[ita][jta] ) && ( coul->ldmp ) );
                if ( ldamp ) {
#ifdef DEBUG_DIPOLE_DAMPING
        printf("damping: %d %d %d %d %d %e %e %d\n",ia,ja,ita,jta,coul->ldamp,types[ita].pol_damp_b[ita][jta],types[ita].pol_damp_c[ita][jta],types[ita].pol_damp_k[ita][jta]);
#endif
                        TT_damping_functions(types[ita].pol_damp_b[ita][jta],
                                             types[ita].pol_damp_c[ita][jta],d,&fdamp1,&fdampdiff1,
                                             types[ita].pol_damp_k[ita][jta]);
                        TT_damping_functions(types[jta].pol_damp_b[ita][jta],
                                             types[jta].pol_damp_c[ita][jta],d,&fdamp2,&fdampdiff2,
                                             types[jta].pol_damp_k[ita][jta]);
                }
                else {
                    fdamp1     = 1.0;
                    fdamp2     = 1.0;
                    fdampdiff1 = 0.0;
                    fdampdiff2 = 0.0;
                }

                expon = exp( - alpha2 * d2 )/ SQRT_PI;
                F0    = erfc( ewald->alphaES * d );
                //#pragma omp task
                //F0    = errfc( alphaES * d ); //buggy with omp 2/07/20
                F1    = F0 +  2.0 * ewald->alphaES * d  * expon;
                F2    = F1 +  4.0 * alpha3  * d3 * expon / 3.0;
                F3    = F2 +  8.0 * alpha5  * d5 * expon / 15.0;
                F4    = F3 + 16.0 * alpha7  * d7 * expon / 105.0;
                F5    = F4 + 32.0 * alpha9  * d9 * expon / 945.0;

                // damping if no damping fdamp == 1 and fdampdiff == 0
                // recursive relation (10) in J. Chem. Phys. 133, 234101 (2010)
                F1d1  = - fdamp1 + 1.0;
                F1d2  = - fdamp2 + 1.0;
                F2d1  = F1d1 + ( d / 3.0 ) * fdampdiff1;
                F2d2  = F1d2 + ( d / 3.0 ) * fdampdiff2;
                //printf("F1d1 %e F1d2 %e F2d1 %e F2d2 %e %e %e %e %e %d\n",F1d1,F1d2,F2d1,F2d2,fdamp1,fdamp2,fdampdiff1,fdampdiff2,ldamp);

                /***** set tensors to zeros */
                for(int i=0; i<3;i++){
                    for(int j=0; j<3;j++){
                        T2.ab[i][j]=0.0;
                        T2.abD1[i][j]=0.0;
                        T2.abD2[i][j]=0.0;
                        for(int k=0; k<3;k++){
                            T3.abc[i][j][k]=0.0;
    		            for(int l=0; l<3;l++){
                                T4.abcd[i][j][k][l]=0.0;
            		        for(int m=0; m<3;m++){
                                    T5.abcde[i][j][k][l][m]=0.0;
                                }
                            }
                        }
                    }
                }
                /*****************************************/
                /* multipole interaction tensor rank = 0 */
                /*****************************************/
                T0.sca = dm1 * F0;

                /*****************************************/
                /* multipole interaction tensor rank = 1 */
                /*****************************************/
                for (int i=0; i<3;i++){
                    T1.a[i] = - rij[i] * dm3;
                    T1.aD1[i] = 0.0;
                    T1.aD2[i] = 0.0;
                    if ( ldamp ) {
                        T1.aD1[i] = T1.a[i] * F1d1;
                        T1.aD2[i] = T1.a[i] * F1d2;
                    }
                    T1.a[i] *= F1;
                }

                /*****************************************/
                /*  multipole interaction tensor rank = 2*/
                /*  nb of components = 9 => reduced = 6  */
                /*  + damping                            */
                /*****************************************/
                F2_dm5   = 3.0 * F2   * dm5;
                F2d1_dm5 = 3.0 * F2d1 * dm5;
                F2d2_dm5 = 3.0 * F2d2 * dm5;

                F1_dm3   = F1   * dm3;
                F1d1_dm3 = F1d1 * dm3;
                F1d2_dm3 = F1d2 * dm3;

                for(int j=0; j<3;j++){
    		        for(int k=0; k<3;k++){
                        T2.ab[j][k]= rij[j] * rij[k] * F2_dm5;
                        if (j == k ) T2.ab[j][j] += -F1_dm3;
                //        printf("T2.ab[%d][%d] = %lf (%lf %lf %lf)\n",j,k,T2.ab[j][k],rij[j],rij[k],F2_dm5);
                        if (ldamp) {
                            T2.abD1[j][k] = rij[j] * rij[k] * F2d1_dm5;
                            T2.abD2[j][k] = rij[j] * rij[k] * F2d2_dm5;
                            if (j == k ) {
                                T2.abD1[j][j] += -F1d1_dm3;
                                T2.abD2[j][j] += -F1d2_dm3;
                            }

                        }
		        }
	        }

                if ( coul->ldip ) {
                    /*******************************************/
             	    /*   multipole interaction tensor rank = 3 */
                    /*   nb of components = 27 => reduced = 10 */
                    /*******************************************/
                    F3_dm7 = F3 * dm7 * 15.0;
    	            for(int i=0; i<3;i++){
    	    	        for(int j=0; j<3;j++){
	    	    	    for(int k=0; k<3;k++){
                                T3.abc[i][j][k]=- rij[i] * rij[j] * rij[k] * F3_dm7;
                                if ( i == j ) T3.abc[i][j][k]+= rij[k] * F2_dm5;
                                if ( i == k ) T3.abc[i][j][k]+= rij[j] * F2_dm5;
                                if ( j == k ) T3.abc[i][j][k]+= rij[i] * F2_dm5;
			    }
		        }
	            }

                    /*******************************************/
                    /*   multipole interaction tensor rank = 4 */
                    /*   nb of components = 81 => reduced = 15 */
                    /*******************************************/
                    F4_dm9 = dm9 * F4 * 105.0;
    	            for(int i=0; i<3;i++){
                        for(int j=0; j<3;j++){
                            for(int k=0; k<3;k++){
                                for(int l=0; l<3;l++){
                                    T4.abcd[i][j][k][l] = rij[i] * rij[j] * rij[k] * rij[l] * F4_dm9;
                                    if ( k == l ) T4.abcd[i][j][k][l] += -rij[i]*rij[j] * F3_dm7;
                                    if ( j == l ) T4.abcd[i][j][k][l] += -rij[i]*rij[k] * F3_dm7;
                                    if ( j == k ) T4.abcd[i][j][k][l] += -rij[i]*rij[l] * F3_dm7;
                                    if ( i == l ) T4.abcd[i][j][k][l] += -rij[j]*rij[k] * F3_dm7;
                                    if ( i == k ) T4.abcd[i][j][k][l] += -rij[j]*rij[l] * F3_dm7;
                                    if ( i == j ) T4.abcd[i][j][k][l] += -rij[k]*rij[l] * F3_dm7;
                                    if ( ( i == j ) && ( k == l ) ) T4.abcd[i][j][k][l] += F2_dm5;
                                    if ( ( i == k ) && ( j == l ) ) T4.abcd[i][j][k][l] += F2_dm5;
                                    if ( ( i == l ) && ( j == k ) ) T4.abcd[i][j][k][l] += F2_dm5;
                                }
                            }
                        }
                    }
                } /* if ldiptask */
                if (coul->lqua) {
                    /*******************************************/
                    /* multipole interaction tensor rank = 5   */
                    /* nb of components = 243 => reduced = ?   */
                    /*******************************************/
                    F5_dm11 = dm11 * F5 * 945.0;
    	            for(int i=0; i<3;i++){
                        for(int j=0; j<3;j++){
                            for(int k=0; k<3;k++){
                                for(int l=0; l<3;l++){
                                    for(int m=0; m<3;m++){
                                        T5.abcde[i][j][k][l][m] = rij[i] * rij[j] * rij[k] * rij[l] * rij[m] * F5_dm11;
                                        if ( l == m ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[j]*rij[k] * F4_dm9;
                                        if ( k == m ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[j]*rij[l] * F4_dm9;
                                        if ( k == l ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[j]*rij[m] * F4_dm9;
                                        if ( j == m ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[k]*rij[l] * F4_dm9;
                                        if ( j == l ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[k]*rij[m] * F4_dm9;
                                        if ( j == k ) T5.abcde[i][j][k][l][m] += - rij[i]*rij[l]*rij[m] * F4_dm9;
                                        if ( i == m ) T5.abcde[i][j][k][l][m] += - rij[j]*rij[k]*rij[l] * F4_dm9;
                                        if ( i == l ) T5.abcde[i][j][k][l][m] += - rij[j]*rij[k]*rij[m] * F4_dm9;
                                        if ( i == k ) T5.abcde[i][j][k][l][m] += - rij[j]*rij[l]*rij[m] * F4_dm9;
                                        if ( i == j ) T5.abcde[i][j][k][l][m] += - rij[k]*rij[l]*rij[m] * F4_dm9;
                                        if ( ( i == j ) && ( k == l ) ) T5.abcde[i][j][k][l][m] += rij[m] * F3_dm7;
                                        if ( ( i == j ) && ( l == m ) ) T5.abcde[i][j][k][l][m] += rij[k] * F3_dm7;
                                        if ( ( i == j ) && ( k == m ) ) T5.abcde[i][j][k][l][m] += rij[l] * F3_dm7;
                                        if ( ( i == k ) && ( j == l ) ) T5.abcde[i][j][k][l][m] += rij[m] * F3_dm7;
                                        if ( ( i == k ) && ( l == m ) ) T5.abcde[i][j][k][l][m] += rij[j] * F3_dm7;
                                        if ( ( i == k ) && ( j == m ) ) T5.abcde[i][j][k][l][m] += rij[l] * F3_dm7;
                                        if ( ( i == l ) && ( k == m ) ) T5.abcde[i][j][k][l][m] += rij[j] * F3_dm7;
                                        if ( ( i == l ) && ( j == m ) ) T5.abcde[i][j][k][l][m] += rij[k] * F3_dm7;
                                        if ( ( j == k ) && ( l == m ) ) T5.abcde[i][j][k][l][m] += rij[i] * F3_dm7;
                                        if ( ( j == k ) && ( i == m ) ) T5.abcde[i][j][k][l][m] += rij[l] * F3_dm7;
                                        if ( ( j == k ) && ( i == l ) ) T5.abcde[i][j][k][l][m] += rij[m] * F3_dm7;
                                        if ( ( j == l ) && ( k == m ) ) T5.abcde[i][j][k][l][m] += rij[i] * F3_dm7;
                                        if ( ( j == l ) && ( i == m ) ) T5.abcde[i][j][k][l][m] += rij[k] * F3_dm7;
                                        if ( ( k == l ) && ( j == m ) ) T5.abcde[i][j][k][l][m] += rij[i] * F3_dm7;
                                        if ( ( k == l ) && ( i == m ) ) T5.abcde[i][j][k][l][m] += rij[j] * F3_dm7;
                                    }
                                }
                            }
                        }
                    }
                }


                /*
                    note :
                    les termes faisant intervenir les tenseurs d'interactions : T0,T2,T4...
                    sont symétriques par changement de direction de l'interaction rij => rji
                    alors que T1,T3,T5 ... ne le sont pas.
                    en pratique : les sommes sur i ou j change de signe pour T1,T3,T5
                */
                /*
                    ===========================================================
                                    charge-charge interaction
                    ===========================================================
                */
                if ( (coul->lqch) && (qch_iOUj) ) {
#ifdef DEBUG_EWALD_DIR_
                    printf("inside charge-charge interaction %d %d %d %d %e %e %e %e\n",ia,ja,simu->atomDec->iaStart,simu->atomDec->iaEnd,qij,T1.a[0],T1.a[1],T1.a[0]);
#endif
                    /*  potential energy */
                    uu += qij * T0.sca;
                    for(int i=0;i<3;i++){
                        // electric field
                        if ( do_ef ) {
                	        ef_dir[ia][i] += -qj * T1.a[i];
                            ef_dir[ja][i] +=  qi * T1.a[i];
                            if ( ldamp ) {
                                ef_dir[ia][i] +=  qj * T1.aD1[i];
                                ef_dir[ja][i] += -qi * T1.aD2[i];
                            }
                        }
                        /* forces */
                        if ( do_forces ){
                            fij[i] = qij * T1.a[i];
                        }
                        // electric field gradient
                        if ( do_efg ) {
                            for(int j=0;j<3;j++){
                                efg_dir[ia][i][j] += -qj * T2.ab[i][j];
                                efg_dir[ja][i][j] += -qi * T2.ab[i][j];
                            }
                        }
                    }
                }
                /*
                   ===========================================================
                                    dipole-dipole interaction
                   ===========================================================
                */
                if ( ( coul->ldip ) && (dip_iETj) ) {
#ifdef DEBUG_EWALD_DIR_
                    printf("inside dipole-dipole interaction  %d %d\n",ia,ja);
#endif
                    for(int i=0; i<3;i++){
                        for(int j=0; j<3;j++){
                            /*  potential energy */
                            uu += - mui[i] * T2.ab[i][j] * muj[j];
                //            printf("potential energy : (%d-%d) %lf mui %lf muj %lf tensor %lf\n", i,j,- mui[i] * T2.ab[i][j] * muj[j], mui[i], muj[j], T2.ab[i][j]);
                            /* electric field */
                            if ( do_ef ) {
                	            ef_dir[ia][i] += muj[j] * T2.ab[i][j] ;
                                ef_dir[ja][i] += mui[j] * T2.ab[i][j] ;
                            }
                            if ( (do_efg) || (do_forces) ) {
                                for(int k=0; k<3;k++){
                                    /* electric field gradient */
                                    efg_dir[ia][i][j] +=  muj[k] * T3.abc[i][j][k];
                                    efg_dir[ja][i][j] += -mui[k] * T3.abc[i][j][k];
                                    /* forces */
                                    fij[k] += -mui[i] * T3.abc[i][k][j] * muj[j];
                                }
                            }
                        }
                    }
                }/* ldiptask */
                /*
                   ===========================================================
                                    charge-dipole interaction
                   ===========================================================
                */
                if ( ( lqchdiptask ) && (dip_iOUj) ) {
#ifdef DEBUG_EWALD_DIR_
                    printf("inside charge-dipole interaction %d %d\n",ia,ja);
#endif
                    for(int i=0; i<3;i++){
                        /*  potential energy */
                        uu += - qi * T1.a[i] * muj[i];
                        uu +=   qj * T1.a[i] * mui[i];
                        /*  forces
                        ----------------------------------------------------------------
                        remarque 1 :
                        ----------------------------------------------------------------
                        pour garder la construction :
                            f(ia) = f(ia) - fij
                            f(ja) = f(ja) + fij
                        en fin de boucle uniquement,
                        nous avons ici un changement de signe sur la somme sur j malgré
                        le fait que le tenseur d'interaction soit paire (e.g T2 )
                        ----------------------------------------------------------------
                        remarque 2 :
                        ----------------------------------------------------------------
                        thole functions only apply to fields not forces
                        ----------------------------------------------------------------
                        */
                        if ( do_forces ) {
                            for(int j=0; j<3;j++){
                                fij[j] += -qi * T2.ab[j][i] * muj[i];
                                fij[j] +=  qj * T2.ab[j][i] * mui[i];
                            }
                        }
                        /* damping */
                        if (ldamp) {
                            /*  potential energy */
                            uu +=  qi *  T1.aD2[i] * muj[i];
                            uu += -qj *  T1.aD1[i] * mui[i];
                            if (do_forces) {
                                for(int j=0; j<3;j++){
                                    /*  forces */
                                    fij[j] += -qj * T2.abD1[i][j] * mui[i];
                                    fij[j] +=  qi * T2.abD2[i][j] * muj[i];
                                }
                            }
                        }
                    }

                } /* charge-dipole */

                /* TOTAL FORCES */
                if (do_forces) {
                    fx_dir[ia] += -fij[0];
                    fy_dir[ia] += -fij[1];
                    fz_dir[ia] += -fij[2];
                    fx_dir[ja] +=  fij[0];
                    fy_dir[ja] +=  fij[1];
                    fz_dir[ja] +=  fij[2];
                }
                /* TOTAL STRESS TENSOR */
                if (do_stress) {
                    for(int i=0;i<3;i++){
                        for(int j=i;j<3;j++){
                            ttau[i][j] += - (rij[i]*fij[j] + rij[j]*fij[i]);
                        }
                    }
                }
            } /* ja */
        } /* ia */
    } /* omp */


    *u_dir = uu;

    if ( do_stress ) {
        ttau[1][0]=ttau[0][1];
        ttau[2][0]=ttau[0][2];
        ttau[2][1]=ttau[1][2];
        for(int i=0; i<3;i++){
            for(int j=0; j<3;j++){
                tau_dir[i][j] =  0.5*ttau[i][j] * simuCell->inveOmegaPU;
            }
        }
    }


#ifdef MPI
    MPI_Allreduce_sumDouble(u_dir,1);
    MPI_Allreduce_sumDouble(fx_dir,simu->nion);
    MPI_Allreduce_sumDouble(fy_dir,simu->nion);
    MPI_Allreduce_sumDouble(fz_dir,simu->nion);
    MPI_Allreduce_sumDouble_R2(ef_dir,simu->nion);
    MPI_Allreduce_sumDouble_R3(efg_dir,simu->nion);
    MPI_Allreduce_sumDouble(tau_dir[0],3);
    MPI_Allreduce_sumDouble(tau_dir[1],3);
    MPI_Allreduce_sumDouble(tau_dir[2],3);
#endif

    /***************************************
            direct to cartesian
     ***************************************/
    for(size_t ia=0; ia < simu->nion; ia++) {
    //    ions[ia].fx += sumfx[ia]; ions[ia].fy += sumfy[ia]; ions[ia].fz += sumfz[ia];
        dirkar ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->A ) ;
    }


}

/******************************************************************************/
/* Multipole expansion of the Ewald sum  in reciprocal space                  */
/******************************************************************************/
void multipole_ES_rec(Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, 
                      double *u_rec  , double (*ef_rec)[3], double (*efg_rec)[3][3],
                      double *fx_rec, double *fy_rec, double *fz_rec , double tau_rec[3][3],
                      bool do_forces, bool do_stress, bool do_ef, bool do_efg){
    Kmesh* km=field->ewald->km;
    CoulInfo* coul=field->coul;

#ifdef DEBUG_EWALD_REC
    printf("inside multipole_ES_rec\n");
#endif
    double uu;
    double kx,ky,kz,Ak,kcoe;
    double fxij,fyij,fzij;
    double qi;
    double k_dot_r;
    double k_dot_mu;
    double rhonk_R,rhonk_I,str;
    double recarg;
    double recarg2;

    double ttau[3][3];
    for (int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            ttau[i][j]=0.0;
        }
    }
    int ik,ia;
    double ckria,skria;
    uu=0;
    //start_timer(simu->timers,STRUCT_FACT);
    //struct_fact(simu->nion, ions, km);
    //mesure_time(simu->timers,STRUCT_FACT);

   #pragma omp parallel default(none) shared(simu,simuCell, ions, km, coul, field, u_rec,ef_rec,efg_rec,fx_rec,fy_rec,fz_rec,tau_rec,do_ef,do_efg,\
                                             do_forces,do_stress,uu,ttau,stderr) \
                                      private(ik,ia,qi,kx,ky,kz,Ak,kcoe,k_dot_mu,rhonk_R,rhonk_I,str,fxij,fyij,fzij,recarg,recarg2,k_dot_r,ckria,skria)
    {
       #pragma omp for reduction (+:uu,ttau,fx_rec[:simu->nion],fy_rec[:simu->nion],fz_rec[:simu->nion],ef_rec[:simu->nion][:3],efg_rec[:simu->nion][:3][:3]) schedule(dynamic,16)
        for (ik=km->kptDec->iaStart;ik<km->kptDec->iaEnd;ik++){
            if (km->kk[ik] == 0.0) continue;
            //if (km->Ak[ik]<1e-7) continue;
            kx   = km->kx[ik];
            ky   = km->ky[ik];
            kz   = km->kz[ik];
            Ak   = km->Ak[ik];
            kcoe = km->kcoe[ik];
//#define DEBUG_EWALD_KPOINTS
#ifdef DEBUG_EWALD_KPOINTS
            printf("%4d %16.8lf %16.8lf %16.8lf %16.8lf %16.8lf %16.8f\n", ik, km->kx[ik], km->ky[ik], km->kz[ik],km->kk[ik],Ak,kcoe);
#endif
            if (0) {//coul->lpim ) { 
                start_timer(simu->timers,CHARGE_DENSITY);
                /* charge density at ik */ 
                if ( ( coul->lqch ) && ( coul->ldip ) ) {
                    //printf("charge_density_qmu\n");
                    charge_density_qmu(km,ions, simu->nion,ik);
                } else {
                    if ( coul->lqch ) charge_density_q (km, ions, simu->nion, ik);
                    if ( coul->ldip ) charge_density_mu(km, ions, simu->nion, ik);
                }
                rhonk_R = km->rhon_R[ik];
                rhonk_I = km->rhon_I[ik];
                mesure_time(simu->timers,CHARGE_DENSITY);
            } 
            else if (1) {
    //start_timer(timers,STRUCT_FACT);
                struct_fact_rhon(km, ions, simu->nion, ik, coul->lqch, coul->ldip, &rhonk_R, &rhonk_I);
    //mesure_time(timers,STRUCT_FACT);
            } 
#ifdef DEBUG_EWALD_REC
            printf("k %d %d %d"ee(3)"\n",ik,kcoul.kptDec.iaStart,kcoul.kptDec.iaEnd,str,rhonk_R,rhonk_I);
#endif
            str =  (rhonk_R*rhonk_R + rhonk_I*rhonk_I) * Ak;
            /* potential energy */
            uu  += str ;

            /* second sum */
            for (ia=0;ia<simu->nion;ia++){
                qi= ions[ia].qia;
                ckria = km->ckria[ik][ia];
                skria = km->skria[ik][ia];
                recarg  = Ak * ( rhonk_I * ckria - rhonk_R * skria );
                recarg2 = Ak * ( rhonk_R * ckria + rhonk_I * skria );

                if ( ( do_ef ) || ( do_forces ) ) {
                    fxij = kx * recarg;
                    fyij = ky * recarg;
                    fzij = kz * recarg;
                }
                if ( do_forces ) {
                    fx_rec[ia] += -qi * fxij;
                    fy_rec[ia] += -qi * fyij;
                    fz_rec[ia] += -qi * fzij;
                    /* no "continue" here : it skipped the electric field and
                       its gradient below when there are no dipoles */
                    if ( coul->ldip ) {
                        k_dot_mu = ( ions[ia].muia[0] * kx + ions[ia].muia[1] * ky + ions[ia].muia[2] * kz ) * recarg2;
                        fx_rec[ia] += kx * k_dot_mu;
                        fy_rec[ia] += ky * k_dot_mu;
                        fz_rec[ia] += kz * k_dot_mu;
                    }
                }
                //if (1) continue;

                if ( do_ef ) {
                    ef_rec[ia][0] += -fxij ;
                    ef_rec[ia][1] += -fyij ;
                    ef_rec[ia][2] += -fzij ;
                }

                if ( do_efg ) {
                    efg_rec[ia][0][0] += kx * kx * recarg2;
                    efg_rec[ia][1][1] += ky * ky * recarg2;
                    efg_rec[ia][2][2] += kz * kz * recarg2;
                    efg_rec[ia][0][1] += kx * ky * recarg2;
                    efg_rec[ia][0][2] += kx * kz * recarg2;
                    efg_rec[ia][1][2] += ky * kz * recarg2;
                }
            }
            if ( do_stress ) {
                ttau[0][0] +=   ( 1.0 - kcoe * kx * kx ) * str;
                ttau[0][1] +=         - kcoe * kx * ky   * str;
                ttau[0][2] +=         - kcoe * kx * kz   * str;
                ttau[1][1] +=   ( 1.0 - kcoe * ky * ky ) * str;
                ttau[1][2] +=         - kcoe * ky * kz   * str;
                ttau[2][2] +=   ( 1.0 - kcoe * kz * kz ) * str;
                /* dipole contribution : rho(k) = sum_i ( q_i + i k.mu_i ) exp(i k.r_i)
                 * depends on k through k.mu_i. Under a strain eps, k -> ( 1 - eps ) k
                 * at fixed mu, so that - d ( Ak |rho(k)|^2 ) / d eps_ab gets the term
                 *     2 Ak k_b Re[ i M_a(k) conj(rho(k)) ] , M(k) = sum_i mu_i exp(i k.r_i)
                 * (pv_tmp in CP2K ewald_methods_tb). It was missing : the virial
                 * pressure of PIM systems was wrong and depended on alphaES. */
                if ( coul->ldip ) {
                    double MR[3]={0.0,0.0,0.0}, MI[3]={0.0,0.0,0.0}, st[3], kv[3]={kx,ky,kz};
                    for (ia=0;ia<simu->nion;ia++){
                        ckria = km->ckria[ik][ia];
                        skria = km->skria[ik][ia];
                        for (int a=0;a<3;a++){
                            MR[a] += ions[ia].muia[a] * ckria;
                            MI[a] += ions[ia].muia[a] * skria;
                        }
                    }
                    for (int a=0;a<3;a++) st[a] = 2.0 * Ak * ( rhonk_I * MR[a] - rhonk_R * MI[a] );
                    /* upper triangle, symmetrized */
                    for (int a=0;a<3;a++){
                        for (int b=a;b<3;b++){
                            ttau[a][b] += 0.5 * ( st[a] * kv[b] + st[b] * kv[a] );
                        }
                    }
                }
            }
        }
    } /* omp parallel */

    /* half mesh and units */
    double ttpiV = 2.0 * TPI * simuCell->inveOmega;
    double tfpiV = 2.0 * ttpiV;
    uu = uu * ttpiV;
    *u_rec =   uu ;

    for (int ia=0;ia<simu->nion;ia++){
        fx_rec[ia] *= tfpiV;
        fy_rec[ia] *= tfpiV;
        fz_rec[ia] *= tfpiV;
        for (int j=0;j<3;j++){
            ef_rec[ia][j] *= tfpiV;
            for (int k=0;k<3;k++){
                efg_rec[ia][j][k] *= tfpiV;
            }
        }
    }
    for (int j=0;j<3;j++){
        for (int k=0;k<3;k++){
            tau_rec[j][k]=ttau[j][k];
        }
    }
    /* only the upper triangle of ttau is accumulated in the k loop
     * (ttau[1][0], ttau[2][0], ttau[2][1] stay at zero): do not average
     * with the lower triangle, it halved the off-diagonal terms */
    tau_rec[1][0]=tau_rec[0][1];
    tau_rec[2][0]=tau_rec[0][2];
    tau_rec[2][1]=tau_rec[1][2];
    for (int j=0;j<3;j++){
        for (int k=0;k<3;k++){
            tau_rec[j][k] = tau_rec[j][k] * ttpiV * simuCell->inveOmegaPU;
        }
    }
#ifdef MPI
    MPI_Allreduce_sumDouble(u_rec,1);
    MPI_Allreduce_sumDouble(fx_rec,simu->nion);
    MPI_Allreduce_sumDouble(fy_rec,simu->nion);
    MPI_Allreduce_sumDouble(fz_rec,simu->nion);
    MPI_Allreduce_sumDouble_R2(ef_rec,simu->nion);
    MPI_Allreduce_sumDouble_R3(efg_rec,simu->nion);
    MPI_Allreduce_sumDouble(tau_rec[0],3);
    MPI_Allreduce_sumDouble(tau_rec[1],3);
    MPI_Allreduce_sumDouble(tau_rec[2],3);
#endif

}

