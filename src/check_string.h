#ifndef CHECK_STRING_H
#define CHECK_STRING_H
#include "constants.h"
#define ALLWD_STR 9 // size of ENUM
#define ALLWD_MAX 16
#define SIZE_ALLOWED_FT 16
#define SIZE_ALLOWED_INTEGRATOR 3
#define SIZE_ALLOWED_RESCALE_INTEGRATOR 1
#define SIZE_ALLOWED_TRUNCATION  3
#define SIZE_ALLOWED_FORMAT_FF 3
#define SIZE_ALLOWED_TYPE_TRAJ 2
#define SIZE_ALLOWED_PIM 2
#define SIZE_ALLOWED_EXTRAPOLATE_DIPOLE 2
#define SIZE_ALLOWED_OPTIMIZER 1
/*typedef enum { 
    SIZE_ALLOWED_FT=16,
    SIZE_ALLOWED_INTEGRATOR=3,
    SIZE_ALLOWED_RESCALE_INTEGRATOR=1,
    SIZE_ALLOWED_TRUNCATION=3,
    SIZE_ALLOWED_FPOSFF=3,
    SIZE_ALLOWED_PIM=2,
    SIZE_ALLOWED_EXTRAPOLATE_DIPOLE=2
} SizeAllowed;*/
typedef enum { 
    FT, 
    INTEGRATOR, 
    RESCALE_INTEGRATOR , 
    TRUNCATION , 
    FORMAT_FF , 
    TYPE_TRAJ , 
    PIM , 
    EXTRAPOLATE_DIPOLE,
    OPTIMIZER
} Strings;

void strcpy_allwd(size_t k,char* source,Strings kind);
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1],Strings kind );
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]);
#endif

