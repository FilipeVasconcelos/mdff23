#include<stdio.h>
#include "field.h"
//
//    bool       lnonbonded; /* non bonded pair potential nmlj bhmftd */
//    bool       lsymmetric; /* are those non bonded potentials symmetric */
//    bool            lnmlj; /* n-m lennard-jones potential */
//    bool           lbhmft; /* Born Huggins-Meyer potential + Fumi-Tossi */
//    bool          lbhmftd; /* Born Huggins-Meyer potential + Fumi-Tossi + Damping */
//    bool       lcoulombic; /* Coulombic/Electrostatic potential */
//    bool lpolar[NTYPEMAX]; /* induced moment from polarizability for type */
//    bool             lpim; /* true if one of the above is true */
//    bool         lpoldamp; /* electric field damping applied to polarizable atoms*/
//    bool          lautoES; /* auto-determination of Ewald parameter from epsw ( accuracy) */
//    double           epsw; /* accuracy of the ewald sum */
//    double        alphaES; /*Ewald sum */
//    int            kES[3]; /* kmax of ewald sum in reciprocal space */
//    double        srcutsq; /* shortrange cut ^2 */
//   double        lrcutsq; /* longrange cut ^2 */
//
/*
        // mass of type
        if (strcmp(buffer,"massit") == 0 ) {
            c=fscanf(fp,"%lf",&massit[kmas]);
            kmas+=1;
        }
        // charges on type
        if (strcmp(buffer,"qit") == 0 ) {
            c=fscanf(fp,"%lf",&qit[kqch]);
            kqch+=1;
        }
*/
//-----------------------------------------------------------------------------
void update_iontype_from_field(bool ionode,Global simu, IonType* types, Ion* ions, FieldInfo field){

    size_t ccs,cc;
    cc=0;
    for ( size_t it=0; it <= (simu.ntype-1);it++) {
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
    types[simu.ntype].nionit=simu.nion;
    types[simu.ntype].invenionit=1./simu.nion;
}


// field read somes ion type info
void init_field(bool ionode, char* filename, FieldInfo* field, IonType* types){

    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");
    size_t kmas=0;
    size_t kchg=0;

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_bool(ionode,fp,buffer,"lcoulombic",&field->lcoulombic);
        read_bool(ionode,fp,buffer,"lnonbonded",&field->lnonbonded);
        read_bool(ionode,fp,buffer,"lnmlj",&field->lnmlj);
        read_double_index(ionode,fp,buffer,&kmas,"massit",&types[kmas].massit);
        read_double_index(ionode,fp,buffer,&kchg,"qit",&types[kchg].qit);
    }
    fclosep(ionode,fp);
}

void field_info(bool ionode, Global simu, FieldInfo field, IonType* types){
    printf("field info :\n");
    printf("lcoulombic : %d\n",field.lcoulombic);
    for (size_t it=0;it<simu.ntype;it++){
        printf("mass[%s] : %lf\n",types[it].atypit,types[it].massit);

    }
}


