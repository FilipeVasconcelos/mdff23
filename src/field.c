#include<stdio.h>
#include<stdlib.h>
#include "nmlj.h"
#include "thermo.h"
#include "field.h"

//-----------------------------------------------------------------------------
void update_iontype_from_field(bool ionode, Global* simu, IonType* types, Ion* ions, FieldInfo* field){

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
            ions[ia].massia     = types[it].massit;
            ions[ia].invemassia = 1.0/types[it].massit;
            /***********************************/
            /*       coulombic field           */
            /***********************************/
            if ( field->lcoulombic ) {
                ions[ia].qia= types[it].qit;
            }
        }
    }
    types[simu->ntype].nionit=simu->nion;
    types[simu->ntype].invenionit=1./simu->nion;
}


// field read somes ion type info
void init_field(bool ionode, char* filename, Global* simu, FieldInfo* field, IonType* types){

    /* ELECTROSTATIC POTENTIAL */
    //if (lcoulombic) {
    //    lrcutsq=cutlongrange*cutlongrange;
    //    if (lautoES) set_autoES();
    //    lpim=is_pim();
    //    init_coulombic();
    //    init_pim(controlfn);
    //}
    // default values
    field->lcoulombic=false;
    field->lnonbonded=false;
    field->lnmlj=false;


    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");
    size_t kmas=0;
    size_t kchg=0;

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_bool(ionode,fp,buffer,"lcoulombic",&field->lcoulombic);
    //    read_bool(ionode,fp,buffer,"lnonbonded",&field->lnonbonded);
        read_bool(ionode,fp,buffer,"lsymmetric",&field->lsymmetric);
        read_bool(ionode,fp,buffer,"lnmlj",&field->lnmlj);
        read_bool(ionode,fp,buffer,"lbhmft",&field->lbhmft);
        read_bool(ionode,fp,buffer,"lbhmftd",&field->lbhmftd);
        read_double_index(ionode,fp,buffer,&kmas,"massit",&types[kmas].massit);
        read_double_index(ionode,fp,buffer,&kchg,"qit",&types[kchg].qit);
    }
    fclosep(ionode,fp);

    /* NON BONDED POTENTIAL */
    if ( (field->lnmlj) || (field->lbhmft) || (field->lbhmftd) ) {
        field->srcutsq=simu->cutshortrange*simu->cutshortrange;
        field->lnonbonded=true;
        printf("debug just before gen_verletlist\n");
        if (simu->lverletL) field->verlet_nb=gen_verletlist(ionode,simu,"verlet_nb",simu->cutshortrange+simu->skindiff);
    }
    if (field->lcoulombic) {
        if (simu->lverletL) field->verlet_coul=gen_verletlist(ionode,simu,"verlet_coul",simu->cutlongrange);
    }
}

void field_info(bool ionode, Global* simu, FieldInfo* field, IonType* types){
    printf("field info :\n");
    printf("lcoulombic : %d\n",field->lcoulombic);
    for (size_t it=0;it<simu->ntype;it++){
        printf("mass[%s] : %lf\n",types[it].atypit,types[it].massit);

    }
}

void update_field()
{
}

/******************************************************************************/
void engforce(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo){
    for(int ia=0;ia< simu->nion;ia++){
        ions[ia].fx=0.0;ions[ia].fy=0.0;ions[ia].fz=0.0;
    }
    //statime(2);
    if (field->lnmlj) {
        sample_config(ionode,simu,ions,"inside engforce before nmlj");
        engforce_nmlj_pbc(simu, simuCell, ions, field, thermo); 
        sample_config(ionode,simu,ions,"inside engforce after nmlj");
    }
    //statime(15);
    //mestime(&engforce_nmljCPUtime,15,2);
    if ( (field->lbhmft) || (field->lbhmftd) ) {
        engforce_bhmftd_pbc(simu, simuCell, ions, field, thermo) ;
    }
    //statime(22);
    //mestime(&engforce_bhmftdCPUtime,22,15);

    /*
    if (lcoulombic) {
        double (*mu)[3];
        double (*ef)[3];
        double (*efg)[3][3];
        mu=malloc(nion*sizeof(*mu));
        ef=malloc(nion*sizeof(*ef));
        efg=malloc(nion*sizeof(*efg));

        statime(23);
        get_dipoles(mu,&u_pol);
        statime(24);
        mestime(&engforce_getdipolesCPUtime,24,23);
        multipole_ES(qia,mu,quadia,&u_coul,&pvir_coul,tau_coul,ef,efg,lqch,ldip,lqua,ldmp,
         do   forces stress ef    efg   dir   rec  inpim  update_sf
                true,  true,  false, false, true, true, false, !lpim);
        statime(25);
        mestime(&engforce_coulCPUtime,25,24);
#ifdef DEBUG_CONGIG_FIELD_COUL
        printf("  u_coul %e\n",u_coul);
        printf("  u_pol %e\n",u_pol);
        sample_config(0);
        sample_field_coulombic(ef,efg);
#endif
        free(mu);
        free(ef);
        free(efg);
        // check for static dipoles 
        // note static quadrupole should be check in case of induced quadrupolar 
        for(int it=0; it< ntype ; it++){
            for (int j=0;j<3;j++){
                if (dipit[it][j] != 0.0 ) ldip = true;
            }
        }

    }
    //statime(3);
    //mestime(&engforceCPUtime,3,2);
    */
}
