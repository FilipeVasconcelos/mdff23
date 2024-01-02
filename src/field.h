#ifndef FIELD_H
#define FIELD_H
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "nmlj.h"
#include "bhmftd.h"
#include "mpiff.h"
#include "verlet.h"
typedef struct FieldInfo{
    bool       lnonbonded; /* non bonded pair potential nmlj bhmftd */
    bool       lsymmetric; /* are those non bonded potentials symmetric */
    bool            lnmlj; /* n-m lennard-jones potential */
    bool           lbhmft; /* Born Huggins-Meyer potential + Fumi-Tossi */
    bool          lbhmftd; /* Born Huggins-Meyer potential + Fumi-Tossi + Damping */
    bool       lcoulombic; /* Coulombic/Electrostatic potential */
    bool lpolar[NTYPEMAX]; /* induced moment from polarizability for type */
    bool             lpim; /* true if one of the above is true */
    bool         lpoldamp; /* electric field damping applied to polarizable atoms*/
    /* ****************************************************************************/
    /*                       EWALD SUMMATION PARAMETERS                           */
    /* ****************************************************************************/
    bool          lautoES; /* auto-determination of Ewald parameter from epsw ( accuracy) */
    double           epsw; /* accuracy of the ewald sum */
    double        alphaES; /*Ewald sum */
    int            kES[3]; /* kmax of ewald sum in reciprocal space */
    /* ****************************************************************************/
    /*                              global parameters                             */
    /* ****************************************************************************/
    double        srcutsq; /* shortrange cut ^2 */
    double        lrcutsq; /* longrange cut ^2 */

    NmljInfo*        nmlj;
    BhmftdInfo*     bhmftd;
    VerletL*        verlet_nb;
    VerletL*        verlet_coul;

} FieldInfo;
void update_iontype_from_field(bool ionode, Global* simu, IonType* types, Ion* ions, FieldInfo* field);
void init_field(bool ionode, char* filename, Global* simu, FieldInfo* field, IonType* types);
void field_info(bool ionode, Global* simu, FieldInfo* field, IonType* types);
void engforce(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field, ThermoInfo* thermo);
#endif
