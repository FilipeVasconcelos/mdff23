#ifndef CONTROL_H
#define CONTROL_H
#include <stdio.h>
#include <stdbool.h>
#include <stddef.h>
FILE* fopen_control(bool ionode, char* filename);
void check_control(bool ionode, char* filename);
void check_type_index(bool ionode, size_t type, size_t it, size_t jt, size_t ntype, const char* strvar);
#endif
