#ifndef CHECK_STRING_H
#define CHECK_STRING_H
#include "constants.h"
#define ALLWD_STR 14 // size of ENUM
#define ALLWD_MAX 16
#define SIZE_ALLOWED_FT 16
#define SIZE_ALLOWED_INTEGRATOR 10
#define SIZE_ALLOWED_RESCALE_INTEGRATOR 3
#define SIZE_ALLOWED_TRUNCATION  3
#define SIZE_ALLOWED_FORMAT_FF 3
#define SIZE_ALLOWED_TYPE_TRAJ 2
#define SIZE_ALLOWED_COORDFF 4
#define SIZE_ALLOWED_PIM 8
#define SIZE_ALLOWED_EXTRAPOLATE_DIPOLE 2
#define SIZE_ALLOWED_OPTIMIZER 2
#define SIZE_ALLOWED_SETVEL 2
#define SIZE_ALLOWED_MSDALGO 2
#define SIZE_ALLOWED_OPTVAR 3
#define SIZE_ALLOWED_VOIS1ALGO 2
typedef enum { 
    FT, 
    INTEGRATOR, 
    RESCALE_INTEGRATOR , 
    TRUNCATION , 
    FORMAT_FF , 
    TYPE_TRAJ , 
    COORDFF , 
    PIM , 
    EXTRAPOLATE_DIPOLE,
    OPTIMIZER,
    SETVEL,
    MSDALGO,
    OPTVAR,
    VOIS1ALGO
} Strings;

void strcpy_allwd(size_t k,char* source,Strings kind);
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1],Strings kind );
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]);
#endif

