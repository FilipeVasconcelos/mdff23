#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <time.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif
#ifdef OMP
#include <omp.h>
#endif
#include "io.h"
#include "timing.h"

void add_timers(size_t* ntimers, TimingInfo* timers, const char* label)
{
    timers[*ntimers].start=0.0;
    timers[*ntimers].cumulative=0.0;
    strcpy(timers[*ntimers].label,label);
    printf("adding timer : %s\n",timers[*ntimers].label);
    (*ntimers)++;
}

/******************************************************************************/
void start_timer(TimingInfo* timers,Timers id)
{
#if defined(MPI) && !defined(OMP)
    timers[id].start=MPI_Wtime();
#elif defined(OMP)
    timers[id].start=omp_get_wtime();
#else
    timers[id].start=clock()/CLOCKS_PER_SEC;
#endif
}
/******************************************************************************/
void mesure_time(TimingInfo* timers,Timers id)
{
#if defined(MPI) && !defined(OMP)
    timers[id].cumulative+=MPI_Wtime() - timers[id].start;
#elif defined(OMP)
    timers[id].cumulative+=omp_get_wtime()- timers[id].start;
#else
    timers[id].cumulative+=(double) clock()/CLOCKS_PER_SEC - timers[id].start;
#endif
    start_timer(timers,id);
}

/******************************************************************************/
void writime_step(size_t step, size_t size, TimingInfo* timers, Timers id)
{
    double elapsed;
#if defined(MPI) && !defined(OMP)
    elapsed=MPI_Wtime() - timers[id].start;
#elif defined(OMP)
    elapsed=omp_get_wtime()- timers[id].start;
#else
    elapsed=(double) clock()/CLOCKS_PER_SEC - timers[id].start;
#endif

    printf("  step : %-6zu  %-6s cpu time : %8.3f (s)\n",step,timers[id].label,elapsed);
}

/******************************************************************************/
void info_timing(bool ionode, double startingTime, size_t ntimers, TimingInfo* timers){
    time_t finishingDate;
    finishingDate = time(NULL);
    char *pfinishingDate;
    pfinishingDate=strdup(asctime(localtime(&finishingDate)));
    if (ionode) {
        printlabel(ionode, "Timing Info");
#ifdef MPI
        double elapsedTime=MPI_Wtime()-startingTime;
#elif OMP
        double elapsedTime=omp_get_wtime()-startingTime;
#else
        double elapsedTime=((double) clock()-startingTime)/CLOCKS_PER_SEC;
#endif
        for (size_t i=0;i<ntimers;i++){
            if (timers[i].cumulative> 0.01*elapsedTime) printf("%-25s : %5.3lf (s) \n",timers[i].label,timers[i].cumulative);
        }
        LSEPARATOR;
        printf("Total Elapsed time : %5.3f (s)\n", elapsedTime );
        LSEPARATOR;
        printf("Date               : %s", pfinishingDate);
    }
    free(pfinishingDate);
}
