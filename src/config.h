#ifndef CONFIG_H
#define CONFIG_H
#define SAMPLE_CONFIG 10
#define NTYPEMAX 16
#define MAX_EXTRAPOLATE_ORDER 5 // for PIM 
#include "field.h"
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
void init_iontype(bool ionode,size_t nion, size_t ntype, IonType* types, Ion* ions, FieldInfo field);
void info_config(bool ionode,char* configname, size_t ntype, size_t nion, double rhoN);
void sample_config(bool ionode, int key);
int  write_config(char* filename, char opt);
void read_header(bool ionode, char *filename, size_t* nion, size_t* ntype, char* configname, Cell* simuCell, IonType* types);
void read_config(bool ionode     , char* filename, size_t nion    , size_t ntype, Cell simuCell,Ion* ions) ;
#endif
