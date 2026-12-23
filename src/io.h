#ifndef IO_H
#define IO_H
#include <stdbool.h>
#include "colors.h"
#include "constants.h"
#include "check_string.h"
#define SEPARATOR  if (ionode) for(int i=0;i<61;i++)  putchar('=');putchar('\n') 
#define LSEPARATOR for(int i=0;i<61;i++)  putchar('-');putchar('\n')
#define BSEPARATOR for(int i=0;i<105;i++) putchar('-');putchar('\n')
#define BLANKLINE  putchar('\n');
#define BSEPF(X) for(int i=0;i<105;i++) fprintf(X,"-");fprintf(X,"\n")
#define io_node if ( ionode )
#define io_pnode if ( ionode && iopnode(md->istep,md->npas,md->nprint) )
#define pError(X) if (ionode) fprintf(stderr,COLOR_RED"ERROR : "COLOR_RES X)
#define pErrorVar(X,...) if (ionode) fprintf(stderr,COLOR_RED"ERROR : "COLOR_RES X,__VA_ARGS__)
#define check_fscanf_fp_ss(X,Y) if (fscanf(fp,SCAN_WORD,X)!=1) pError(Y)
#define check_fscanf_fp_lf(X,Y) if (fscanf(fp,FORMAT_LF(1),X)!=1) pError(Y)
#define check_fscanf_fp_zu(X,Y) if (fscanf(fp,FORMAT_ZU(1),X)!=1) pError(Y)
#define check_fscanf_fp_ss_var(X,Y,...) if (fscanf(fp,SCAN_WORD,X)!=1) pErrorVar(Y,__VA_ARGS__)
#define check_fscanf_fp_lf_var(X,Y,...) if (fscanf(fp,FORMAT_LF(1),X)!=1) pErrorVar(Y,__VA_ARGS__)
#define check_fscanf_fp_zu_var(X,Y,...) if (fscanf(fp,FORMAT_ZU(1),X)!=1) pErrorVar(Y,__VA_ARGS__)
#define check_fscanf_fp_dd_var(X,Y,...) if (fscanf(fp,FORMAT_DD(1),X)!=1) pErrorVar(Y,__VA_ARGS__)

#define LOWERCASE 97

// prototypes
FILE* fopenp(bool ionode, char* filename,char* option);
void fclosep(bool ionode, FILE* fp);
bool get_ionode(int myrank);
void headerstdout(bool ionode, char *starting_time, int numprocs);
bool iopnode(size_t step,size_t npas, size_t nprint);
bool iopsnode(int step,int npas, int nprint,int start);

void print_tensor(bool ionode, char* label, double tens[3][3], double unit) ;
void printlabel(bool ionode, char* label);
void read_string(bool ionode, FILE* fp, char buffer[MAX_LEN+1], char* strvar, int* var, Strings kind);
void read_int(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, int* var);
void read_ints(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, int var[], size_t size);
void read_double(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, double* var);
void check_nlines(bool ionode, size_t index, size_t ntype, char* strvar);
void read_double_index(bool ionode,FILE* fp,char buffer[MAX_LEN+1],size_t* index, size_t ntype, char* strvar, double* var);
void read_double_types(bool ionode,FILE* fp,char buffer[MAX_LEN+1],size_t ntype, char* strvar, double var[][NTYPEMAX]);
void read_bool(bool ionode, FILE* fp, char buffer[MAX_LEN+1], char* strvar, bool* var);
int get_int_control(bool ionode, char* control_filename, char* strvar);
const char* component(size_t k);
#endif
