#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "io.h"
#include "distance.h"
/******************************************************************************/
/* ldist : distances between the ions of POSFF (as calc = 'dist' of mdff)     */
/*  - smallest distance (stop if < 0.001 A)                                   */
/*  - DISTFF : histogram of the distances, number of pairs in [r, r + 0.01[   */
/*             (each pair counted once), up to the largest distance           */
/******************************************************************************/
void distance_tab(bool ionode, Global* simu, Cell* simuCell, Ion* ions)
{
    const double resdis=0.01;
    size_t nion=simu->nion;
    /* largest minimum image distance : half the sum of the cell vector lengths */
    int pandis=(int)(0.5*(simuCell->Anorm[0]+simuCell->Anorm[1]+simuCell->Anorm[2])/resdis)+1;
    long* dist=calloc(pandis+1,sizeof(long));
    double* sx=malloc(nion*sizeof(double));
    double* sy=malloc(nion*sizeof(double));
    double* sz=malloc(nion*sizeof(double));
    for (size_t ia=0;ia<nion;ia++) {
        sx[ia]=ions[ia].rx; sy[ia]=ions[ia].ry; sz[ia]=ions[ia].rz;
        kardir(&sx[ia],&sy[ia],&sz[ia],simuCell->B);
    }
    double mindis=1e5;
    size_t imin=0, jmin=0;
    for (size_t ia=0;ia+1<nion;ia++) {
        for (size_t ja=ia+1;ja<nion;ja++) {
            double rxij=sx[ia]-sx[ja], ryij=sy[ia]-sy[ja], rzij=sz[ia]-sz[ja];
            pbc(&rxij,&ryij,&rzij,simuCell->A);
            double rij=sqrt(rxij*rxij+ryij*ryij+rzij*rzij);
            if (rij < mindis) { mindis=rij; imin=ia; jmin=ja; }
            if (rij < 0.001) {
                if (ionode) printf("ERROR: DISTANCE between atoms %zu and %zu is very small %12.6f\n",ia+1,ja+1,rij);
                exit(1);
            }
            int k=(int)(rij/resdis);
            if ( (k<0) || (k>pandis) ) {
                if (ionode) printf("ERROR: out of bound dist in distance_tab %d %d %f\n",k,pandis,rij);
                exit(1);
            }
            dist[k]++;
        }
    }
    if (ionode) {
        printlabel(true, "Distances (ldist)");
        printf("smallest distance = %13.5f%6zu%6zu%6s%6s\n",mindis,imin+1,jmin+1,ions[imin].atypia,ions[jmin].atypia);
        int last=0;
        for (int k=0;k<=pandis;k++) if (dist[k]) last=k;
        FILE* fp=fopen("DISTFF","w");
        fprintf(fp,"#           r(A)   npairs\n");
        for (int k=0;k<=last;k++) fprintf(fp,"%16.8f%8ld\n",k*resdis,dist[k]);
        fclose(fp);
        printf("write DISTFF\n\n");
    }
    free(dist); free(sx); free(sy); free(sz);
}
