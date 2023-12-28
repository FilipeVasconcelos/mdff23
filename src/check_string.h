#ifndef CHECK_STRING_H
#define CHECK_STRING_H
#include "constants.h"
#define SIZE_ALLOWED_FT 16
int check_string(bool ionode, char* label, char buffer[MAX_LEN+1], char allowed[][MAX_LEN+1], size_t size_allowed);
int check_boolstring(bool ionode,char* label,char buffer[MAX_LEN+1]);
#endif

