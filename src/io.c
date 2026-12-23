#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <sys/utsname.h>
#include <time.h>
#ifdef MPI
#include <mpi.h>
#endif
#include "constants.h"
#include "io.h"
#include "colors.h"
#include "check_string.h"

// ****************************************************************************
FILE* fopenp(bool ionode, char* filename,char* option){
    FILE * fp;
    fp = fopen (filename, option);
    if (NULL == fp ) {
        pError("file ");
        printf("%s not found\n",filename);
#ifdef MPI
        MPI_Finalize();
#endif
        exit(1);
    }
    return fp;
}
// ****************************************************************************
void fclosep(bool ionode, FILE* fp) {
    if (fclose(fp))     {
       io_node printf("error closing file.\n");
#ifdef MPI
        MPI_Finalize();
#endif
       exit(2);
    }
}



/******************************************************************************/
void read_int(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, int* var){
    if (strcmp(buffer,strvar) == 0 ) {
        if (fscanf(fp,"%d",var)!=1){
            pErrorVar("reading variable %s\n",strvar);
            exit(1);
        }
    }
}
/******************************************************************************/
void read_ints(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, int var[], size_t size){
    if (strcmp(buffer,strvar) == 0 ) {
        for(size_t k=0;k<size;k++){
            if (fscanf(fp,"%d",&var[k])!=1){
                pErrorVar("reading variable array %s\n",strvar);
                printf("     at index :%zu",k);
                exit(1);
            }
        }
    }
}
/******************************************************************************/
void read_double(bool ionode,FILE* fp,char buffer[MAX_LEN+1],char* strvar, double* var){
    if (strcmp(buffer,strvar) == 0 ) {
        if (fscanf(fp,"%lf",var)!=1){
            pErrorVar("reading variable %s\n",strvar);
            exit(1);
        }
    }
}
/******************************************************************************/
/* true if the next word is a number, the position in the file is not changed */
static bool next_is_number(FILE* fp){
    char word[MAX_LEN+1];
    char* end;
    long pos=ftell(fp);
    bool number=false;
    if (fscanf(fp,SCAN_WORD,word)==1) {
        strtod(word,&end);
        number = (*end=='\0');
    }
    fseek(fp,pos,SEEK_SET);
    return number;
}
/******************************************************************************/
/* one value for each pair of types : upper triangle, line by line            */
/* missing values at the end keep their default                               */
void read_double_types(bool ionode,FILE* fp,char buffer[MAX_LEN+1],size_t ntype, char* strvar, double var[][NTYPEMAX]){
    if (strcmp(buffer,strvar) == 0 ) {
        size_t nread=0;
        for(int it=0;it<ntype;it++){
            for(int jt=it;jt<ntype;jt++){
                if (!next_is_number(fp)) continue;
                if (fscanf(fp,"%lf",&var[it][jt])!=1){
                    pErrorVar("reading variable %s\n",strvar);
                    exit(1);
                }
                nread++;
            }
        }
        size_t npairs=ntype*(ntype+1)/2;
        if (nread<npairs) {
            io_node printf("WARNING : %s has %zu values for %zu pairs of types, the last ones keep their default\n",
                           strvar,nread,npairs);
        }
        if (next_is_number(fp)) {
            pErrorVar("%s has more than %zu values (number of pairs of types)\n",strvar,npairs);
            exit(1);
        }
    }
}
/******************************************************************************/
/* stop if a keyword is given for more types than in the configuration file   */
void check_nlines(bool ionode, size_t index, size_t ntype, char* strvar){
    if (index<ntype) return;
    pErrorVar("%s is given more than %zu times (number of types)\n",strvar,ntype);
    exit(1);
}
/******************************************************************************/
/* one line for each type, in the order of the configuration file             */
void read_double_index(bool ionode,FILE* fp,char buffer[MAX_LEN+1],size_t* index, size_t ntype, char* strvar, double* var){
    if (strcmp(buffer,strvar) == 0 ) {
        check_nlines(ionode,*index,ntype,strvar);
        if (fscanf(fp,"%lf",var)!=1){
            pErrorVar("reading variable %s\n",strvar);
            exit(1);
        }
        (*index)++;
    }
}
/******************************************************************************/
void read_bool(bool ionode, FILE* fp, char buffer[MAX_LEN+1], char* strvar, bool* var){
    if (strcmp(buffer,strvar) == 0 ) {
        if (fscanf(fp,SCAN_WORD,buffer)!=EOF) {
            *var=check_boolstring(ionode,strvar,buffer);
        }
        else {
            pErrorVar("reading variable %s\n",strvar);
            exit(1);
        }
    }
}

/******************************************************************************/
// !!! var is an int !!! check_string return the position in allowed_string ...
void read_string(bool ionode, FILE* fp, char buffer[MAX_LEN+1], char* strvar, int* var, Strings kind){
    if (strcmp(buffer,strvar) == 0 ) {
        if (fscanf(fp,SCAN_WORD,buffer)!=EOF) {
            *var=check_string(ionode,strvar,buffer,kind); 
        }
        else {
            pErrorVar("reading variable %s\n",strvar);
            exit(1);
        }
    }
}

/******************************************************************************/
void headerstdout(bool ionode, char *starting_time, int numprocs){

    char *username = getenv("USER");
    char *plural;
    plural = ((numprocs>1) ? "s" : "\0");
    struct utsname hostname;
    uname(&hostname);
    if (ionode) {
        printf("                            \\\\|//                          \n");
        printf("                           -(o o)-                           \n");
        printf("========================oOO==(_)==OOo========================\n");
        printf(" ____    ____  ______   ________  ________                 \n");
        printf("|_   \\  /   _||_   _ `.|_   __  ||_   __  |                \n");
        printf("  |   \\/   |    | | `. \\ | |_ \\_|  | |_ \\_|_____   ______  \n");
        printf("  | |\\  /| |    | |  | | |  _|     |  _|  / ___ `./ ____ `.\n");
        printf(" _| |_\\/_| |_  _| |_.' /_| |_     _| |   |_/___) |`'  __) |\n");
        printf("|_____||_____||______.'|_____|   |_____|  .'____.'_  |__ '.\n");
        printf("                                         / /_____| \\____) |\n");
        printf("                                         |_______|\\______.'\n");
        printf("\n");
        SEPARATOR;
        printf("MOLECULAR DYNAMICS ...for fun in 202X ... but now in C ;)    \n");
        printf("filipe.manuel.vasconcelos@gmail.com                          \n");
        printf("Running on : %d node%s\n",numprocs,plural);
        printf("by user    : %s\n",username);
        printf("host       : %s %s %s\n",hostname.nodename,
                                       hostname.sysname,
                                       hostname.machine);
        printf("Date       : %s", starting_time);
        SEPARATOR; 
    }
}

/******************************************************************************/
bool get_ionode(int myrank){
    return myrank==0 ? true : false;
}

/******************************************************************************/
bool iopnode(size_t step,size_t npas,size_t nprint){
    /* nprint = 0 : no md section read (opt, vib ...) => no md printing */
    if (nprint == 0) return false;
    return ( (step % nprint==0 || step == npas ) && (step >= 0) );
}

/******************************************************************************/
bool iopsnode(int step,int npas,int nprint,int start){
    if (nprint <= 0) return false;
    return ( ( (step==start) || (step % nprint==0) || (step == npas ) ) && (step >= start) );
}

/******************************************************************************/
void printlabel(bool ionode, char* label){
    if(ionode){
        LSEPARATOR;
        printf("%s\n",label);
        LSEPARATOR;
    }
}

/******************************************************************************/
void print_tensor(bool ionode, char* label, double tens[3][3], double unit) {
    double iso=0.0;
    if (ionode) {
        printf("%s\n",label);
        for(size_t i=0;i<3;i++){
            for(size_t j=0;j<3;j++){
                printf("%16.8lf",tens[i][j]*unit);
            }
            putchar('\n');
            iso+=tens[i][i]*unit;
        }
        printf("iso : %lf\n",iso/3.0);
    }
}

/******************************************************************************/
int get_int_control(bool ionode, char* control_filename, char* strvar){
    printf("in get_int_control\n");
    int var=1;
    FILE* fp=fopenp(ionode, control_filename,"r");
    char buffer[MAX_LEN+1];
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_int(ionode, fp,buffer,strvar, &var);
    }

    fclosep(ionode,fp);
    printf("in get_int_control %d\n",var);
    return var ;
}

const char* component(size_t k)
{
    switch (k) {
        case 0 :
            return "x";
        case 1 :
            return "y";
        case 2 :
            return "z";
        default :
            return "";
    }
    return "";
}

