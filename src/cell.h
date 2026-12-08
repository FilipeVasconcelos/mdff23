#ifndef CELL_H
#define CELL_H

typedef struct CELL {
    double A[3][3];               // direct basis vector
    double B[3][3];               // reciprocal basis vectors
    double G[3][3];               // metric tensor (A^T A)
    double Anorm[3];              // norm of direct basis vectors
    double Bnorm[3];              // norm of reciprocal basis vectors
    double Omega;                 // Ω : volume ( direct )
    double inveOmega;             // 1/Ω (direct)
    double inveOmegaPU;           // 1/Ω (direct) in press_unit -> P = NkT / V
    double ROmega;                // volume ( reciprocal )
    double w[3];                  // perpendicular width (direct)
    double ang[3];                // angles ( direct )
    double rw[3];                 // perpendicular width (reciprocal)
    double rang[3];               // angles ( reciprocal )
} Cell;

//prototypes
void lattice(Cell * C);
void kardir (double *vx, double *vy, double *vz , double basis[3][3]);
void dirkar (double *vx, double *vy, double *vz , double basis[3][3]);
void pbc(double *rxij,double *ryij,double *rzij, double basis[3][3]);
void info_simuCell(bool ionode,Cell* C);
void angles_(double *ang, double (*basis)[3], double *norm);
#endif /* CELL_H */
