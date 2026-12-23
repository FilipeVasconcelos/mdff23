#ifndef FIELD_H
#define FIELD_H
#include "io.h"
#include "constants.h"
#include "config.h"
#include "thermo.h"
#include "coulombic.h"
#include "nmlj.h"
#include "bmhftd.h"
#include "morse.h"
#include "ewald.h"
#include "mpiff.h"
#include "verlet.h"
#include "pim.h"
typedef struct FieldInfo{
    bool       lnonbonded; /* non bonded pair potential nmlj bmhftd */
    bool            lnmlj; /* n-m lennard-jones potential */
    bool           lbmhft; /* Born-Mayer-Huggins-Fumi-Tosi potential */
    bool          lbmhftd; /* Born-Mayer-Huggins-Fumi-Tosi potential + Damping */
    bool           lmorse; /* Morse potential */
    bool       lcoulombic; /* Coulombic/Electrostatic potential */
    bool             lpim; /* true if one of the types[it].lpolar is true */
    bool         lpoldamp; /* electric field damping applied to polarizable atoms*/

    NmljInfo*        nmlj;
    BmhftdInfo*    bmhftd;
    MorseInfo*      morse;
    CoulInfo*        coul;
    EwaldInfo*      ewald;
    PIMInfo*          pim;
    VerletL*    verlet_nb;
    VerletL*  verlet_coul;

} FieldInfo;
void update_iontype_from_field(bool ionode, Global* simu, IonType* types, Ion* ions, FieldInfo* field);
void init_field(bool ionode, char* filename, Global* simu, Cell* simuCell, FieldInfo* field, IonType* types, ThermoInfo* thermo);
void field_info(bool ionode, Global* simu, FieldInfo* field, IonType* types);
void engforce(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types,FieldInfo* field, MDInfo* md, ThermoInfo* thermo);
#endif
