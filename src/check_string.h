#ifndef CHECK_STRING_H
#define CHECK_STRING_H
#include "constants.h"
#define ALLWD_STR 3 // size of ENUM
#define ALLWD_MAX 16
#define SIZE_ALLOWED_FT 16
#define SIZE_ALLOWED_INTEGRATOR 3
#define SIZE_ALLOWED_RESCALE_INTEGRATOR 1


typedef enum { FT, INTEGRATOR, RESCALE_INTEGRATOR } Strings;
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1],Strings kind );
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]);
#endif

