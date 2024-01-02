#ifndef CONFIG_H
#define CONFIG_H
#include "global.h"
#include "cell.h"
#define SAMPLE_CONFIG 10
#define NTYPEMAX 16
#define MAX_EXTRAPOLATE_ORDER 5 // for PIM 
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
} IonType;

typedef struct ION{
double                            rx,ry,rz; /* postion of ion */
double                            vx,vy,vz; /* velocitie of ion */
double                            fx,fy,fz; /* forces on ion */
double                         rxs,rys,rzs; /* save position */
double                              massia; /* mass of ion */
double                          invemassia; /* inverse of masse of ion */
char                             atypia[3]; /* string type of ion */
size_t                               typia; /* type of ion */
double                                 qia; /* charge of ion */

} Ion;
void info_config(bool ionode, Global simu);
void sample_config(bool inode, Global* simu,Ion* ions, char* label);
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType* types);
void read_config(bool ionode     , char* filename, Global* simu, Cell* simuCell,Ion* ions) ;
void write_config(bool ionode, char* filename, char* opt, Cell* simuCell, Global* simu, IonType* types, Ion* ions);
#endif
