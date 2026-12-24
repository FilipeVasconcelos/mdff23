#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include "control.h"
#include "constants.h"
#include "thermo.h"
#include "mathff.h"
#include "nmlj.h"
#include "bmhftd.h"
#include "coulombic.h"
#include "field.h"
#include "pim.h"
//#define DEBUG_ENGFORCE

//-----------------------------------------------------------------------------
void update_iontype_from_field(bool ionode, Global* simu, IonType* types, Ion* ions, FieldInfo* field){

    printf("debug : update_iontype\n");
    if(simu->lrdf) return;
    size_t ccs,cc;
    cc=0;
    for ( size_t it=0; it <= (simu->ntype-1);it++) {
        ccs = cc;
        cc  = cc + types[it].nionit;
        for ( size_t ia=ccs;ia<=(cc-1);ia++) {
            ions[ia].massia     = types[it].massit;
            ions[ia].invemassia = 1.0/types[it].massit;
            /***********************************/
            /*       coulombic field           */
            /***********************************/
            if ( field->lcoulombic ) {
                ions[ia].qia= types[it].qit;
                for (int i=0;i<3;i++){
                    ions[ia].dipia[i] = types[it].dipit[i];
                    ions[ia].muia[i]  = types[it].dipit[i]; // muia == dipia if no pim
                    for (int j=0;j<3;j++){
                        ions[ia].quadia[i][j]=types[it].quadit[i][j];
                    }
                }
                for(int i=0;i<MAX_EXTRAPOLATE_ORDER;i++){
                    for (int j=0;j<3;j++){
                        ions[ia].dipia_ind[i][j]=0.0;
                    }
                }
            }
            /***********************************/
            /*       pim field                 */
            /***********************************/
            if (( field->lcoulombic) && (types[it].lpolar)) {
                for (int i=0;i<3;i++){
                    for (int j=0;j<3;j++){
                        ions[ia].polia[i][j]=types[it].polit[i][j];
                        ions[ia].invepolia[i][j]=ions[ia].polia[i][j];
                    }
                }
                //invert polia matrix
                switch (invertmatrix3x3(ions[ia].invepolia)) {
                    case 1 : 
                        pError("call to DGETRF failed in invertmatrix3x3\n");
                        break;
                    case 2: 
                        pError("call to DGETRI failed in invertmatrix3x3\n");
                        break;
                }

#ifdef DEBUG_POLIA
                printf("ia %d polia\n",ia);
                for (int i=0;i<3;i++){
                    for (int j=0;j<3;j++){
                        printf("%f ",ions[ia].polia[i][j]);
                    }
                    putchar('\n');
                }
                putchar('\n');
                printf("ia %d invert polia\n",ia);
                for (int i=0;i<3;i++){
                    for (int j=0;j<3;j++){
                        printf("%f ",ions[ia].invepolia[i][j]);
                    }
                    putchar('\n');
                }
                putchar('\n');
#endif
            }
            /***********************************/
        }
    }
    types[simu->ntype].nionit=simu->nion;
    types[simu->ntype].invenionit=1./simu->nion;
}


/******************************************************************************/
// field read somes ion type info
void init_field(bool ionode, char* filename, Global* simu, Cell* simuCell, FieldInfo* field, IonType* types, ThermoInfo* thermo){

    // default values
    field->lcoulombic=false;
    field->lnonbonded=false;
    field->lnmlj=false;
    field->lbmhftd=false;
    field->lbmhft=false;
    field->lmorse=false;

    if (simu->lrdf) return ;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    size_t kmas=0;
    for (size_t it=0;it<simu->ntype;it++) types[it].massit=1.0;

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_bool(ionode,fp,buffer,"lcoulombic",&field->lcoulombic);
        read_bool(ionode,fp,buffer,"lnmlj",&field->lnmlj);
        read_bool(ionode,fp,buffer,"lbmhft",&field->lbmhft);
        read_bool(ionode,fp,buffer,"lbmhftd",&field->lbmhftd);
        read_bool(ionode,fp,buffer,"lmorse",&field->lmorse);
        read_double_index(ionode,fp,buffer,&kmas,simu->ntype,"massit",&types[kmas].massit);
    }
    fclosep(ionode,fp);
    if (simu->lmd && kmas<simu->ntype) {
        if (ionode) printf("WARNING : massit is given for %zu types out of %zu, the mass of the others is 1\n",kmas,simu->ntype);
    }
    if ( (field->lnmlj || field->lbmhft || field->lbmhftd || field->lmorse) && simu->cutshortrange<=0.0 ) {
        pError("cutshortrange should be given (> 0) with a non bonded potential\n");
        exit(1);
    }
    if ( field->lcoulombic && simu->cutlongrange<=0.0 ) {
        pError("cutlongrange should be given (> 0) with lcoulombic\n");
        exit(1);
    }

    field_info(ionode,simu,field,types);
    if (simu->lverletList) field->verlet_coul=init_verletlist(ionode,simu,"verlet_coul",simu->cutlongrange+simu->skindiff);
    if (simu->lverletList) field->verlet_nb  =init_verletlist(ionode,simu,"verlet_nb",simu->cutshortrange+simu->skindiff);

    /* NON BONDED POTENTIAL */
    if ( (field->lnmlj) || (field->lbmhft) || (field->lbmhftd) || (field->lmorse) ) {
        field->lnonbonded=true;
        // init non bonded potential
        // n-m lennard jones potential
        if (field->lnmlj) {
            field->nmlj=malloc(sizeof(NmljInfo));
            init_nmlj(ionode, filename, simu, simuCell, types, field, thermo);
        }
        // Born-Mayer-Huggins-Fumi-Tosi (+ damping)
        if ( (field->lbmhft) || (field->lbmhftd) ) {
            field->bmhftd=malloc(sizeof(BmhftdInfo));
            init_bmhftd(ionode, filename, simu, simuCell, types, field, thermo);
        }
        // Morse
        if (field->lmorse) {
            field->morse=malloc(sizeof(MorseInfo));
            init_morse(ionode, filename, simu, types, field);
        }
    }
    if (field->lcoulombic) {
        field->ewald=malloc(sizeof(EwaldInfo));
        init_ewald(ionode, filename, simu, simuCell, field->ewald);
        field->coul=malloc(sizeof(CoulInfo));            
        init_coulombic(ionode, filename, simu, simuCell, types, field->coul);
        if (field->coul->lpim) {
            field->pim=malloc(sizeof(PIMInfo));            
            init_pim(ionode, filename, field->pim);
        }
    }
}

/******************************************************************************/
void field_info(bool ionode, Global* simu, FieldInfo* field, IonType* types){
    printlabel(true, "Field info");
    if ( (field->lnmlj) || (field->lbmhft) || (field->lbmhftd) || (field->lmorse) ) printf("non bonded potential\n");
    if ( field->lcoulombic) printf("coulombic potential\n");
    if (simu->lverletList) printf("verlet list used\n"); 
    for (size_t it=0;it<simu->ntype;it++){
        printf("mass[%2s] : %12.4lf\n",types[it].atypit,types[it].massit);
    }
}

/******************************************************************************/
void engforce(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, FieldInfo* field, MDInfo* md, ThermoInfo* thermo){

    start_timer(simu->timers,ENGFORCE);

    for(int ia=0;ia< simu->nion;ia++){
        ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
    }
    if (field->lnmlj) {
        start_timer(simu->timers,NMLJ);
        engforce_nmlj_pbc(simu, simuCell, ions, field, thermo); 
        mesure_time(simu->timers,NMLJ);
    }
    //printf("debug forces after engforce_nmlj: %lf %lf %lf\n",ions[0].fx,ions[0].fy,ions[0].fz);
    if ( (field->lbmhft) || (field->lbmhftd) ) {
        start_timer(simu->timers,BMHFTD);
        engforce_bmhftd_pbc(simu, simuCell, ions, field, thermo) ;
        mesure_time(simu->timers,BMHFTD);
    }
    if (field->lmorse) {
        start_timer(simu->timers,BMHFTD);
        engforce_morse_pbc(simu, simuCell, ions, field, thermo) ;
        mesure_time(simu->timers,BMHFTD);
    }
    if (field->lcoulombic) {
        double (*ef)[3];
        bool cata=false;
        ef=malloc(simu->nion*sizeof(*ef));
        if (field->coul->lpim) {
            start_timer(simu->timers,DIPOLE);
            get_dipoles_from_pola(ionode,simu, simuCell, ions, types, field, thermo, field->pim, md, &thermo->u_pol, &cata);
            mesure_time(simu->timers,DIPOLE);
        }
        /* dipoles of the Wannier centres : total dipole = static + induced + Wannier */
        if (field->coul->lwannier) {
            double (*mu_wfc)[3]=malloc(simu->nion*sizeof(*mu_wfc));
            moment_from_wfc(ionode, simu, simuCell, ions, types, field->coul, mu_wfc);
            for (int ia=0;ia<simu->nion;ia++){
                for (int i=0;i<3;i++){
                    if (!field->coul->lpim) ions[ia].muia[i]=ions[ia].dipia[i];
                    if (field->coul->ldip_wfc) ions[ia].muia[i]+=mu_wfc[ia][i];
                }
            }
            free(mu_wfc);
        }
        double dummy;
        CoulInfo save_info;
        copyCoulInfo(*field->coul, &save_info);
       // if (cata) {
       //     updateCoulInfo(field->coul,field->coul->lqch,false,field->coul->ldmp,field->coul->lqua,field->coul->lpim);
       // }
        start_timer(simu->timers,COUL);
        multipole_ES(ionode,simu,simuCell,ions,types,field, thermo, &dummy, ef,
    //          forces stress    ef    efg   dir   rec  inpim  update_sf               
                true,  true,  true, field->coul->doefg, true, true, false, true);
        mesure_time(simu->timers,COUL);
        copyCoulInfo(save_info,field->coul);
#ifdef DEBUG_CONGIG_FIELD_COUL
        printf("  u_coul %e\n",thermo->u_coul);
        printf("  u_pol %e\n",thermo->u_pol);
        sample_config(0);
        sample_field_coulombic(ef,efg);
#endif
        for(int ia=0;ia<simu->nion;ia++){
            for(int i=0;i<3;i++){
                ions[ia].efia[i]=ef[ia][i];
            }
        }
        if (!simu->lefg) write_efall(ionode, "EFALL", "w", simu, simuCell, types, ions);
        if ( (field->coul->doefg) && (!simu->lefg) ) {
            write_efgall(ionode, "EFGALL", "w", simu, simuCell, types, ions);
            write_nmrff(ionode, "NMRFF", "w", simu, types, ions, field->coul->lefg_vasp_sign);
        }
        free(ef);
    }
#ifdef DEBUG_ENGFORCE
    printf("out of engforce\n");
#endif
    mesure_time(simu->timers,ENGFORCE);
}
