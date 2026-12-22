#include <stdio.h>
#include <string.h>
#include <math.h>

#include "io.h"
#include "constants.h"
#include "cell.h"
#include "mathff.h"


/******************************************************************************/
void lattice(Cell * C)
{
    C->G[0][0] = C->A[0][0]*C->A[0][0] +
                 C->A[1][0]*C->A[1][0] +
                 C->A[2][0]*C->A[2][0] ;
    C->G[1][0] = C->A[1][0]*C->A[1][1] +
                 C->A[2][0]*C->A[2][1];
    C->G[2][0] = C->A[2][0]*C->A[2][2];
    C->G[1][1] = C->A[1][1]*C->A[1][1] +
                 C->A[2][2]*C->A[2][2];
    C->G[2][1] = C->A[2][1]*C->A[2][2];
    C->G[0][2] = C->G[2][0];
    C->G[1][2] = C->G[2][1];
    C->G[2][2] = C->A[2][2]*C->A[2][2];

    expro(C->B[0],C->A[1],C->A[2]);
    expro(C->B[1],C->A[2],C->A[0]);
    expro(C->B[2],C->A[0],C->A[1]);


    // volume ( direct )
    double omega;
    omega = C->B[0][0]*C->A[0][0] +
            C->B[1][0]*C->A[1][0] +
            C->B[2][0]*C->A[2][0];
    C->Omega=omega;
    C->inveOmega=1.0/omega;
    C->inveOmegaPU=1.0/(omega*PRESS_UNIT);

    // shortest distance between opposite faces
    for(int i=0;i<3;i++){
        C->w[i] = omega/sqrt(C->B[0][i]*C->B[0][i] +
                             C->B[1][i]*C->B[1][i] +
                             C->B[2][i]*C->B[2][i]);
    }

    for(int i=0;i<3;i++) {
        for(int j=0;j<3;j++) {
            C->B[i][j]=C->B[i][j] * C->inveOmega ;
        }
    }
    
    // norms (direct and reciprocal)
    for (int i=0;i<3;i++) {
        C->Anorm[i]=0.0;
        C->Bnorm[i]=0.0;
        for(int j=0;j<3;j++) {
            C->Anorm[i]+=C->A[j][i]*C->A[j][i];
            C->Bnorm[i]+=C->B[j][i]*C->B[j][i];
        }
        C->Anorm[i]=sqrt(C->Anorm[i]);
        C->Bnorm[i]=sqrt(C->Bnorm[i]);
    }
    // angles (direct)
    double ang[3];
    angles_(ang,C->A,C->Anorm);
    for(int i=0;i<3;i++){
        C->ang[i]=ang[i];
    }
    // volume ( reciprocal )
    C->ROmega = C->B[0][0]*C->A[0][0] +
                C->B[1][0]*C->A[1][0] +
                C->B[2][0]*C->A[2][0];

    // shortest distance between opposite faces
    for(int i=0;i<3;i++){
        C->rw[i]=C->ROmega/sqrt(C->A[0][i]*C->A[0][i]+
                                C->A[1][i]*C->A[1][i]+
                                C->A[2][i]*C->A[2][i]);
    }
    // angles ( reciprocal )
    angles_(ang,C->B,C->Bnorm);
    for(int i=0;i<3;i++){
        C->rang[i]=ang[i];
    }
    /*
    printf("cell volume : %12.20f\n",omega);
    printf("%f %f %f\n",Cell->B[0][0],Cell->B[1][0],Cell->B[2][0]);
    printf("%f %f %f\n",Cell->B[0][1],Cell->B[1][1],Cell->B[2][1]);
    printf("%f %f %f\n",Cell->B[0][2],Cell->B[1][2],Cell->B[2][2]);
    */
}

/******************************************************************************/
void angles_(double *ang, double (*basis)[3], double *norm){

    double radian = 180 / PI; 
    ang[0]=0.0;ang[1]=0.0;ang[2]=0.0;
    for(int i=0;i<3;i++){
        ang[0] += basis[i][2] * basis[i][1];
        ang[1] += basis[i][0] * basis[i][2];
        ang[2] += basis[i][0] * basis[i][1];
    }
    ang[0] /= ( norm[2] * norm[1] );
    ang[1] /= ( norm[0] * norm[2] );
    ang[2] /= ( norm[0] * norm[1] );

    for(int i=0;i<3;i++){
        ang[i] = acos ( ang[i] ) * radian;
    }
}

/******************************************************************************/
/* kardir : cartesian -> direct coordinates, x_i = r . m_i (rows m_i of the   */
/*          reciprocal basis B)                                               */
/* dirkar : direct -> cartesian coordinates, r = sum_i x_i m_i (rows m_i of   */
/*          the direct basis A)                                               */
/******************************************************************************/
void kardir(double *x, double *y, double *z, double m[3][3])
{
    const double r[3]={*x,*y,*z};
    *x=r[0]*m[0][0]+r[1]*m[0][1]+r[2]*m[0][2];
    *y=r[0]*m[1][0]+r[1]*m[1][1]+r[2]*m[1][2];
    *z=r[0]*m[2][0]+r[1]*m[2][1]+r[2]*m[2][2];
}

/******************************************************************************/
void dirkar(double *x, double *y, double *z, double m[3][3])
{
    const double r[3]={*x,*y,*z};
    *x=r[0]*m[0][0]+r[1]*m[1][0]+r[2]*m[2][0];
    *y=r[0]*m[0][1]+r[1]*m[1][1]+r[2]*m[2][1];
    *z=r[0]*m[0][2]+r[1]*m[1][2]+r[2]*m[2][2];
}

/******************************************************************************/
void info_cell_(char* label     , double basis[3][3],\
                double norm[3]  , double width[3]   ,\
                double angles[3], double volume ){

    char *tvec;
    tvec= ((strcmp(label,"Direct") == 0 ) ) ? "_vector " : "*_vector";
    LSEPARATOR;
    printf("%16s basis : \n",label);
    LSEPARATOR;
    for(int j=0;j<3;j++){
        printf("%c%s %14s",j+LOWERCASE,tvec,"=");
        for (int i=0;i<3;i++){
            printf("%12.4f",basis[j][i]);
        }
        putchar('\n');
    }
    putchar('\n');
    printf("cell param.            =");
    for (int i=0;i<3;i++){
        printf("%12.4f",norm[i]);
    }
    printf("\nperpend. width         =");
    for (int i=0;i<3;i++){
        printf("%12.4f",width[i]);
    }
    printf("\nangles                 =");
    for (int i=0;i<3;i++){
        printf("%12.4f",angles[i]);
    }
    printf("\nvolume                 =%12.4f\n",volume);
}

/******************************************************************************/
void info_simuCell(bool ionode, Cell* C){

    if (ionode) {
        info_cell_("Direct",C->A,C->Anorm,C->w,C->ang,C->Omega);
        info_cell_("Reciprocal",C->B,C->Bnorm,C->rw,C->rang,C->ROmega);
        LSEPARATOR;
    }
}

/******************************************************************************/
//minimum image convention
void pbc(double *rxij,double *ryij,double *rzij, double basis[3][3]){
    double sxij = *rxij - nint(*rxij);
    double syij = *ryij - nint(*ryij);
    double szij = *rzij - nint(*rzij);
    *rxij = sxij * basis[0][0] + syij * basis[1][0] + szij * basis[2][0];
    *ryij = sxij * basis[0][1] + syij * basis[1][1] + szij * basis[2][1];
    *rzij = sxij * basis[0][2] + syij * basis[1][2] + szij * basis[2][2];
}


