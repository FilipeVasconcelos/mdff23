#ifndef COULOMBIC_H
#define COULOMBIC_H
#include <stdbool.h>
#include "global.h"
#include "cell.h"
#include "config.h"
typedef struct CoulInfo {
    bool lqch; // has charges
    bool ldip; // has dipoles
    bool ldmp; // has damping
    bool lqua; // has quadrupoles
    bool lpim; // polarizable ion model 
    bool lefg_vasp_sign; // NMRFF with the sign convention of VASP / GULP (as mdff)
    bool doefg; // electric field gradient at ions (EFGALL) as doefg in mdff
    bool lwannier; // some types carry Wannier centres (types[it].lwfc > 0)
    bool ldip_wfc; // the dipoles of the Wannier centres enter the electrostatics
    bool lwrite_dip_wfc; // write the dipoles of the Wannier centres in DIPWFC
    double rcut_wfc; // radius around an ion where its Wannier centres are searched
} CoulInfo;

/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
void sample_field_coulombic(bool ionode, Global* simu,Ion* ions, char* label, double (*ef)[3],double (*efg)[3][3]);
void init_coulombic(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, CoulInfo* coul);
void info_coulombic(bool ionode, Global* simu, IonType* types, CoulInfo* coul);
void copyCoulInfo(CoulInfo source, CoulInfo* destination);
void updateCoulInfo(CoulInfo* coul,bool lqch, bool ldip, bool ldmp, bool lqua, bool lpim);
#endif
