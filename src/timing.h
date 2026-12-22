#ifndef TIMING_H
#define TIMING_H

#define SIZE_TIMERS 16

typedef enum { 
    ENGFORCE,
    NMLJ,
    BMHFTD,
    COUL,
    COUL_DIR,
    COUL_REC,
    CHARGE_DENSITY,
    STRUCT_FACT,
    DIPOLE,
    MDSTEP,
    VERLET,
    PROP_AGATE,
    OPTIMISATION
} Timers;

typedef struct TimingInfo{
    double          start;
    double     cumulative;
    char label[MAX_LEN+1];
} TimingInfo;

//prototypes
void add_timers(size_t* ntimers, TimingInfo* timers, const char* label);
TimingInfo* initTimer(const char* label);
void info_timing(bool ionode,double startingTime, size_t ntimers, TimingInfo* timers);
void start_timer(TimingInfo* timers,Timers id);
void mesure_time(TimingInfo* timers,Timers id);
void writime_step(size_t step, size_t size, TimingInfo* timers, Timers id);
#endif
