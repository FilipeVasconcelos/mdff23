#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "constants.h"
#include "check_string.h"


static size_t size_allowed[ALLWD_STR]={16,3,1,3,3};
static char all_strings_allowed[ALLWD_STR][ALLWD_MAX][MAX_LEN+1] = {  
    {"yes","no","y","n","Y","N", "Yes","No","True","False","true","false","t","f","T","F"},
    {"nve-lf","nve-vv","nvt-nhcn"},
    {"nve-vv"},
    {"no","linear","quadratic"},
    {"rnn","rvn","rvf"}
};

/******************************************************************************/
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1], Strings kind){
    /*printf("inside check string\n");
    printf("kind : %d\n",kind);
    printf("size_allowed : %zu\n",size_allowed[kind]);
    printf("all_strings_allowed : %s\n",all_strings_allowed[kind][0]);
    */
    int check=-1;
    for (size_t k=0;k<size_allowed[kind];k++){
        if (strcmp(buffer,all_strings_allowed[kind][k]) == 0){
            check=k;
        }
    }
    if (check<0){
        pError("value not allowed in input file\n");
        printf("%s %s\n",label,buffer);
        exit(-1);
    }
    return check;
}

//int check_fscanf(char* label, int out, int check){
//    return out = check ;
//}


/******************************************************************************/
/* return true if index is even  */
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]){
    return check_string(ionode,label,buffer,FT) %2==0;
}

