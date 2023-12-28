#ifndef IO_H
#define IO_H
#include <stdbool.h>
#include "colors.h"
#include "constants.h"
#define SEPARATOR  if (ionode) for(int i=0;i<61;i++)  putchar('=');putchar('\n') 
#define LSEPARATOR for(int i=0;i<61;i++)  putchar('-');putchar('\n')
#define BSEPARATOR for(int i=0;i<105;i++) putchar('-');putchar('\n')
#define BLANKLINE  putchar('\n');
#define BSEPF(X) for(int i=0;i<105;i++) fprintf(X,"-");fprintf(X,"\n")
#define io_node if ( ionode )
#define io_pnode if ( ionode && iopnode(istep,npas,nprint) )
#define pError(X) if (ionode) fprintf(stderr,RED"ERROR : "RES X)
#define pErrorVar(X,Y) if (ionode) fprintf(stderr,RED"ERROR : "RES X"%s",Y)

#define LOWERCASE 97

// prototypes
FILE* fopenp(bool ionode, char* filename,char* option);
void fclosep(bool ionode, FILE* fp);
bool get_ionode(int myrank);
void headerstdout(char *starting_time, int numprocs, bool ionode);
int iopnode(int step,int npas, int nprint);
int iopsnode(int step,int npas, int nprint,int start);
int read_bool_param(bool ionode, char* filename,char* strvar, bool* var);

void read_double_index(bool ionode,FILE* fp,char buffer[MAX_LEN+1],size_t* index, char* strvar, double* var);
void read_bool(bool ionode, FILE* fp, char buffer[MAX_LEN+1], char* strvar, bool* var);
#endif
