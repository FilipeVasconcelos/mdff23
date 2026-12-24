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
                                       SIZE_ALLOWED_OPTIMIZER,
                                       SIZE_ALLOWED_SETVEL,
                                       SIZE_ALLOWED_MSDALGO,
                                       SIZE_ALLOWED_OPTVAR,
                                       SIZE_ALLOWED_VOIS1ALGO};

static char all_strings_allowed[ALLWD_STR][ALLWD_MAX][MAX_LEN+1] = {  
    {"yes","no","y","n","Y","N", "Yes","No","True","False","true","false","t","f","T","F"}, // FT
    /* the index is md->egrator : keep the order (new integrators are appended) */
    {"nve-lf","nve-vv","nvt-nhcn","nvt-nh","npt-nhcnp",
     "nve-be","nve-lfq","nvt-and","nvt-nhc2","npe-vv"},                                     // INTEGRATOR 
    {"nve-vv","nve-be","npe-vv"},                                                           // RESCALE_INTEGRATOR (names, see md.c)
    {"no","linear","quadratic"},                                                            // TRUNCATION
    {"rnn","rvn","rvf"},                                                                    // FORMAT_FF
    {"FF","XDATCAR"},                                                                       // TYPE_TRAJ
    {"Direct","Cartesian","D","C"},                                                         // COORDFF
    {"scf","scf_kO_precond","scf_kO_subspace","scfkO","scfkOv4","scf_kO_precond_linmin","scf_kO_linmin","scf_kO_precond_linmin_aspc"},  // PIM (3,4,7 : old names)
    {"poly","aspc"},                                                                        // EXTRAPOLATE_DIPOLE
    {"lbfgs","sastry"},                                                                     // OPTIMIZER
    {"MaxwBoltz","Uniform"},                                                                // SETVEL
    {"otf_frenkel","otf_multwin"},                                                          // MSDALGO
    {"pos","cel","all"},                                                                    // OPTVAR
    {"fixed","sann"},                                                                       // VOIS1ALGO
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

