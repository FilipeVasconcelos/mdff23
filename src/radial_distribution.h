#ifndef RDF_H
#define RDF_H
#include "global.h"
#include "cell.h"
/* ****************************************************************************/
/*                              global parameters                             */
/* ****************************************************************************/
typedef struct RadialInfo {
    double                                 dr; /* resolution */
    int                                 nconf; /* number of configuration */
    double                              cutgr; /* */
    int                                 nbins; /* */
    int             (*gr)[NTYPEMAX][NTYPEMAX]; /* */
} RadialInfo;
/* ****************************************************************************/
/*                                prototypes                                  */
/* ****************************************************************************/
int rdf_readtraj(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, RadialInfo* rdf);
void free_rdf(RadialInfo* rdf);
void write_rdf(bool ionode, Global* simu, Cell* simuCell, RadialInfo* rdf, IonType* types);
void get_gr(Global* simu, Cell* simuCell, Ion* ions, RadialInfo* rdf);
void init_rdf(bool ionode, char* filename, Global* simu, Cell* simuCell, RadialInfo* rdf, IonType* types);
void info_rdf(bool ionode, RadialInfo* rdf);
#endif
