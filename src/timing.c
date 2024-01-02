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

/******************************************************************************/
void info_timing(bool ionode, double startingTime){
    printlabel(ionode, "Timing Info  \n");
    time_t finishingDate;
    finishingDate = time(NULL);
    char *pfinishingDate;
    pfinishingDate=strdup(asctime(localtime(&finishingDate)));
    if (ionode) {
        printf("\n");
        SEPARATOR;
#ifdef MPI
        double elapsedTime=MPI_Wtime()-startingTime;
#elif OMP
        double elapsedTime=omp_get_wtime()-startingTime;
#else
        double elapsedTime=((double) clock()-startingTime)/CLOCKS_PER_SEC;
#endif
        printf("Elapsed time : %5.3f (s)\n", elapsedTime );
        printf("Date         : %s", pfinishingDate);
    }
    free(pfinishingDate);
}
