#ifndef MPIFF_H
#define MPIFF_H
#ifdef MPI
#include <mpi.h>
#endif

typedef struct Dec
{
    int dimData;
    int iaStart;
    int iaEnd;
    char* label;
} Dec ;

int do_split(bool ionode, int n,int np,int mrank, Dec* dec,char* lab);
void MPI_Allreduce_sumDouble( double *localSum, int ndim);
void MPI_Allreduce_sumDouble_R2(double (*inout)[3], int ndim);
void MPI_Allreduce_sumDouble_R3(double (*inout)[3][3], int ndim);
#endif
