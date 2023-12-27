#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <sys/utsname.h>
#include <time.h>
#ifdef MPI
#include <mpi.h>
#endif

/******************************************************************************/
bool get_ionode(int myrank){
    return myrank==0 ? true : false;
}

/******************************************************************************/
int iopnode(int step,int npas,int nprint){
    return ( (step % nprint==0 || step == npas ) && (step >= 0) );
}

/******************************************************************************/
int iopsnode(int step,int npas,int nprint,int start){
    return ( (step % nprint==0 || step == npas ) && (step >= start) );
}



