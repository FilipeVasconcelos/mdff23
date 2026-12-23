#ifndef GLOBAL_H
#define GLOBAL_H
#include "io.h"
#include "cell.h"
#include "mpiff.h"
#include "timing.h"
typedef struct GLOBAL{
    size_t                nion;
    double             invnion;
    double        thirdinvnion;
    size_t               ntype;
    double                rhoN;
    char configname[MAX_LEN+1];
    // type of calculations 
    bool               lstatic;  /* perform static calculation                             [default : false] */
    bool                   lmd;  /* perform md run                                         [default : false] */
    bool                  lrdf;  /* radial distribution function                           [default : false] */
    bool                  lopt;  /* optimisation run                                       [default : false] */
    bool                 ldist;  /* distance table from POSFFF                             [default : false] */
    bool                  lvib;  /* vibrational analysis from ISCFF (hessian, dos, band)   [default : false] */
    bool                lvois1;  /* first neighbours of the configurations of TRAJFF       [default : false] */
    bool                  lefg;  /* electric field gradient of the configurations of TRAJFF [default : false] */
    //  
    bool              lreduced;  /* print out quantities in reduced units see constant.h                     */
    bool             lreducedN;  /* print out quantities in reduced units of number of ions                  */
    bool           lverletList;  /* use verlet list                                        [default : true]  */
    bool              lpstress;  /* print stress tensor for short and longrange inteaction [default : false] */
    // format of FF configuration files POSFF, TRAJFF, ISCFF
    char allwd_format_ff[SIZE_ALLOWED_FORMAT_FF][MAX_LEN+1];
    int                 fposff;  /* Format of POSFF                                        [default : rnn ]  */
    int                ftrajff;  /* Format of TRAJFF                                       [default : rnn ]  */
    int              type_traj;  /* type file in output for trajectectory FF or XDATCAR */
    int                coordff;  /* Coordinate system Direct or Cartesian */
    double       cutshortrange;  /* cut off for shortrange interaction (nmlj,bmhftd)                         */
    double        cutlongrange;  /* cutl off for longrange interaction (coulombic)                           */
    double            skindiff;  /* skin distance in verlet list                                             */
    bool                 lseed;  /* true if seed is given in the control file                                */
    int                   seed;  /* fixed seed of the random number generator (initial velocities, csvr).
                                    If absent, the seed is taken from the clock and changes at each run      */
    double             cutsrsq;
    double             cutlrsq;

    // timing information 
    size_t                         ntimers;
    TimingInfo         timers[SIZE_TIMERS];
    // atomic parallelisation 
    Dec*                           atomDec;

} Global;

void set_global(Global* simu, size_t nion, size_t ntype, char* configname, Cell* C);
void info_global(bool ionode, Global* simu);
Global* init_global(bool ionode, char* filename);
void global_controlf(bool ionode,char* filename,Global* simu);
#endif
