#ifndef CHECK_STRING_H
#define CHECK_STRING_H
#include "constants.h"
#define ALLWD_STR 5 // size of ENUM
#define ALLWD_MAX 16
#define SIZE_ALLOWED_FT 16
#define SIZE_ALLOWED_INTEGRATOR 3
#define SIZE_ALLOWED_RESCALE_INTEGRATOR 1
#define SIZR_ALLOWED_TRUNCATION
#define ALLWD_FORMAT_POSFF_STR 3


typedef enum { FT, INTEGRATOR, RESCALE_INTEGRATOR , TRUNCATION , FPOSFF } Strings;
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1],Strings kind );
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]);
#endif

