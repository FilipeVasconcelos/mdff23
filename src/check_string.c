#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "constants.h"
#include "check_string.h"
/******************************************************************************/
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1], char allowed[][MAX_LEN+1], size_t size_allowed){
    int check=-1;
    for (int k=0;k<size_allowed;k++){
        if (strcmp(buffer,allowed[k]) == 0){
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
    static char allowed_FT_str[16][MAX_LEN+1]={"yes","no","y","n", "Y","N", "Yes","No",
                                               "True","False","true","false","t","f","T","F"};
    return check_string(ionode,label,buffer,allowed_FT_str,SIZE_ALLOWED_FT) %2==0;
}

