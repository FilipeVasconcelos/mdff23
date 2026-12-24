#ifndef CONFIG_H
#define CONFIG_H
#include "global.h"
#include "cell.h"
#define SAMPLE_CONFIG 10
#define NTYPEMAX 8
#define MAX_EXTRAPOLATE_ORDER 5 // for PIM 
typedef enum { 
    CONTFF=0,
    POSFF= 0,
    TRAJFF=0,
    ISCFF=0,
    XDATCAR=1    
} TypeFile;
                                
typedef struct IonType {
/* ****************************************************************************/
/*                            on type quantities                              */
/* ****************************************************************************/
size_t                  ntype;
double                 massit;
size_t                 nionit; /* last one is nion */
double             invenionit; /* 1/nionit */
char                atypit[3]; /* string type */
double                    qit; /* charge type */
double               dipit[3]; /* dipole type */
double           quadit[3][3]; /* quadrupole type */
bool                   lpolar; /* induced moment from polarizability for type */
int                      lwfc; /* Wannier centres : n > 0 centres per ion of this type, -1 the centres themselves */
double            polit[3][3]; /* dipole polarizability tensor if lpolar = true*/
/* dipole damping */
bool   lpoldamping[NTYPEMAX][NTYPEMAX];
/*
  lpoldamping[i][j][k] for type i and interaction bewteen type j and k
*/
double  pol_damp_b[NTYPEMAX][NTYPEMAX];
double  pol_damp_c[NTYPEMAX][NTYPEMAX];
int     pol_damp_k[NTYPEMAX][NTYPEMAX];
} IonType;

typedef struct ION{
double                                rx,ry,rz; /* postion of ion */
double                                vx,vy,vz; /* velocity of ion */
double                                fx,fy,fz; /* force on ion */
double                             rxs,rys,rzs; /* save position */
double                             fxs,fys,fzs; /* force at t-dt (beeman) */
double                                  massia; /* mass of ion */
double                              invemassia; /* inverse of masse of ion */
char                                 atypia[3]; /* string type of ion */
size_t                                   typia; /* type of ion */
double                                     qia; /* charge of ion static */
double                              (dipia)[3]; /* dipole of ion static */
double                              (muia)[3];  /* dipole of ion static +induced */
double (dipia_ind)[MAX_EXTRAPOLATE_ORDER+1][3]; /* save induced dipole of ion */
double                          (quadia)[3][3]; /* quadrupole of ion static */
double                           (polia)[3][3]; /* polarizability tensor on ion */
double                       (invepolia)[3][3]; /* inverse polarizability tensor on ion */
double                               (efia)[3];  /* electric field at ion */
double                          (efgia)[3][3];  /* electric field gradient at ion (if doefg) */
} Ion;

void init_zeros_ions(size_t nion, Ion* ions);
void info_config(bool ionode, Global simu);
void sample_config(bool inode, Global* simu,Ion* ions, IonType* types, char* label);
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType* types);
void update_typeinfo_on_ion(Global* simu, IonType* types, Ion* ions);
void read_config(bool ionode, char* filename, Global* simu, Cell* simuCell,Ion* ions, IonType* types) ;
void write_config(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions, 
                  int ff, size_t step, TypeFile format, int coord);
void write_dipff(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions);
void write_nmrff(bool ionode, char* filename, char* opt, Global* simu, IonType* types, Ion* ions, bool vasp_sign);
void write_efgall(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions);
void write_efall(bool ionode, char* filename, char* opt, Global* simu, Cell* simuCell, IonType* types, Ion* ions);
void read_next_traj (bool ionode, FILE *fp, Global* simu, Cell* simuCell, Ion* ions);
void center_of_mass_pos(Global* simu, Ion* ions, double** com);
void center_of_mass_vel(Global* simu, Ion* ions, double** com);
void center_of_mass_frc(Global* simu, Ion* ions, double** com);
void print_com(bool ionode, IonType* types, size_t size, double** com, char* label);
#endif
