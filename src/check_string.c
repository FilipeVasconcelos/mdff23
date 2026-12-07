#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "constants.h"
#include "check_string.h"

static size_t size_allowed[ALLWD_STR]={SIZE_ALLOWED_FT,
                                       SIZE_ALLOWED_INTEGRATOR, 
                                       SIZE_ALLOWED_RESCALE_INTEGRATOR,
                                       SIZE_ALLOWED_TRUNCATION, 
                                       SIZE_ALLOWED_FORMAT_FF, 
                                       SIZE_ALLOWED_TYPE_TRAJ, 
                                       SIZE_ALLOWED_COORDFF, 
                                       SIZE_ALLOWED_PIM, 
                                       SIZE_ALLOWED_EXTRAPOLATE_DIPOLE,
                                       SIZE_ALLOWED_OPTIMIZER};

static char all_strings_allowed[ALLWD_STR][ALLWD_MAX][MAX_LEN+1] = {  
    {"yes","no","y","n","Y","N", "Yes","No","True","False","true","false","t","f","T","F"}, // FT
    {"nve-lf","nve-vv","nvt-nhcn","nvt-nh","npt-nhcnp"},                                                    // INTEGRATOR 
    {"nve-vv"},                                                                             // RESCALE_INTEGRATOR
    {"no","linear","quadratic"},                                                            // TRUNCATION
    {"rnn","rvn","rvf"},                                                                    // FORMAT_FF
    {"FF","XDATCAR"},                                                                       // TYPE_TRAJ
    {"Direct","Cartesian","D","C"},                                                         // COORDFF
    {"scf","scf_kO_precond","scf_kO_subspace","scfkO","scfkOv4"},                         // PIM (last two : old names)
    {"poly","aspc"},                                                                        // EXTRAPOLATE_DIPOLE
    {"lbfgs"},                                                                              // OPTIMIZER
};

void strcpy_allwd(size_t k,char* source,Strings kind){
    strcpy(source,all_strings_allowed[kind][k]);
}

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

