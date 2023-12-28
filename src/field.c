#include<stdio.h>
#include "io.h"
#include "config.h"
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
// field read somes ion type info
void init_field(bool ionode, char* filename, FieldInfo* field, IonType* types){

    char buffer[MAX_LEN+1];
    FILE* fp=fopenp(ionode, filename,"r");
    size_t kmas;
    size_t kchg;

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_bool(ionode,fp,buffer,"lcoulombic",&field->lcoulombic);
        read_bool(ionode,fp,buffer,"lnonbonded",&field->lnonbonded);
        read_bool(ionode,fp,buffer,"lnmlj",&field->lnmlj);
        read_double_index(ionode,fp,buffer,&kmas,"massit",&types[kmas].massit);
        read_double_index(ionode,fp,buffer,&kchg,"qit",&types[kchg].qit);
    }
    fclosep(ionode,fp);
}

void field_info(bool ionode, size_t ntype, FieldInfo field, IonType* types){
    printf("field info :\n");
    printf("lcoulombic : %d\n",field.lcoulombic);
    for (size_t it=0;it<ntype;it++){
        printf("mass[%s] : %lf\n",types[it].atypit,types[it].massit);

    }
}


