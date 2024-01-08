#ifndef VERLET_H
#define VERLET_H
#define VNLMAX 500

typedef struct VERLETL
{
    int *list,*point;
    double cut;
    char* label;
    double *xvl,*yvl,*zvl; /* last positions when verlet list was updated */
    size_t updatevl;
} VerletL;

VerletL* init_verletlist(bool ionode, Global* simu, char* label, double cut);
void gen_pbc_verletlist(bool ionode, Global* simu, Cell* simuCell, Ion* ions, FieldInfo* field);
void free_verletlist(VerletL* vlist);
void check_verletlist(bool ionode, Global* simu, Cell* simuCell, Ion* ions, VerletL* vlist, FieldInfo* field, MDInfo* md);
#endif
