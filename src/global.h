#ifndef GLOBAL_H
#define GLOBAL_H
#include "io.h"
#include "cell.h"
#include "mpiff.h"
typedef struct GLOBAL{
    size_t                nion;
    double             invnion;
    double        thirdinvnion;
    size_t               ntype;
    double                rhoN;
    char configname[MAX_LEN+1];
    int                 fposff;  /* Format of POSFF                                        [default : 0 ]    */
    int                ftrajff;  /* Format of TRAJFF                                       [default : 0 ]    */
    bool              lverletL;  /* use verlet list                                        [default : true]  */
    double            skindiff;  /* skin distance in verlet list */
    bool               lstatic;  /* perform static  calculation                            [default : false] */
    bool                   lmd;  /* perform static  calculation                            [default : false] */
    bool              lreduced;  /* print out quantities in reduced units see constant.h */
    bool             lreducedN;  /* print out quantities in reduced units of number of ions */
    bool                  lrdf;  /* calcul radial distribution function */
    double       cutshortrange;  /* cut off for shortrange interaction (nmlj,bhmftd) */
    double        cutlongrange;  /* cutl off for longrange interaction (coulombic) */
    double             cutsrsq;
    double             cutlrsq;
    bool              lpstress;  /* print stress tensor for short and longrange inteaction [default : false] */
    char allwd_format_ff[SIZE_ALLOWED_FORMAT_FF][MAX_LEN+1];
    Dec*                           atomDec;

} Global;

void info_global(bool ionode, Global* simu);
Global* init_global(bool ionode, size_t nion, size_t ntype, char* configname, Cell* C, char* filename);
void global_controlf(bool ionode,char* filename,Global* simu);
#endif
