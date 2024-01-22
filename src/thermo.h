#ifndef THERMO_H
#define THERMO_H
#define OSZHEADER "   step      Time/Temp   Etot/Pressure    Ekin/Pvir_nb  Utot/Pvir_coul      U_nb/Omega     U_coul/Htot\n"
#include "md.h"
typedef struct ThermoInfo{
    double            e_kin; /* Kinetic energy                                */
    double            e_nvt; /* Nose Hoover thermostat  (conserved quantity)  */
    double            u_tot; /* Total Potential Energy                        */
    double             u_lj; /* Nmlj potential energy                         */
    double         u_bhmftd; /* BHMFTD potential energy                       */
    double           u_coul; /* Coulombic potential energy                    */
    double            u_pol; /* Polarizabily energy                           */
    double          pvir_lj; /* Pvirial nmlj                                  */
    double      pvir_bhmftd; /* Pvirial BHMFTD                                */
    double        pvir_coul; /* Pvirial coulombic                             */
    double         pressure; /* Pressure                                      */
    double     tau_lj[3][3]; /* nmlj stress tensor                            */
    double tau_bhmftd[3][3]; /* BHMFTD stress tensor                          */
    double   tau_coul[3][3]; /* Electrostatic stress tensor                   */
    double      csvr_conint; /* CSVR Stochastic velocity rescaling (conserved quantity) */
} ThermoInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
typedef struct FieldInfo FieldInfo;
ThermoInfo* init_thermo();
void info_thermo(bool ionode, int key, int step, FILE* fp, Cell* simuCell, 
                 Global* simu, FieldInfo* field, MDInfo* md, ThermoInfo* Thermo);
#endif
