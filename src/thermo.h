#ifndef THERMO_H
#define THERMO_H
#define OSZHEADER "   step      Time/Temp   Etot/Pressure    Ekin/Pvir_nb  Utot/Pvir_coul      U_nb/Omega     U_coul/Htot\n"
#include "md.h"
typedef struct ThermoInfo{
    double            e_kin; /* kinetic energy */
    double            e_nvt; /* Nose Hoover thermostat "energy" (conserved quantity) */
    double            u_tot;
    double             u_lj; /* nmlj potential energy */
    double         u_bhmftd; /* BHMFTD potential energy */
    double           u_coul; /* coulombic potential energy */
    double            u_pol; /* polarizabily energy */
    double          pvir_lj; /* Pvirial nmlj */
    double      pvir_bhmftd; /* Pvirial BHMFTD */
    double        pvir_coul; /* Pvirial coulombic */
    double     tau_lj[3][3]; /* nmlj stress tensor */
    double tau_bhmftd[3][3]; /* BHMFTD stress tensor */
    double   tau_coul[3][3]; /* electrostatic stress tensor */
} ThermoInfo;

/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
typedef struct FieldInfo FieldInfo;
ThermoInfo* init_thermo();
void info_thermo(bool ionode, int key, int step, FILE* fp, Cell* simuCell, 
                 Global* simu, FieldInfo* field, MDInfo* md, ThermoInfo* Thermo);
#endif
