#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "constants.h"
#include "io.h"
#include "control.h"
#include "global.h"
#include "config.h"
#include "mathff.h"

#include "radial_distribution.h"



/******************************************************************************/
void init_rdf(bool ionode, char* filename, Global* simu, Cell* simuCell, RadialInfo* rdf, IonType* types)
{

    rdf->dr  = 0.1;
    rdf->nconf = 0;
    rdf->cutgr = 0.5 * dmin3(simuCell->w[0],simuCell->w[1],simuCell->w[2]);

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);

    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_double(ionode,fp,buffer,"dr",&rdf->dr);
        read_int(ionode,fp,buffer,"nconf",&rdf->nconf);
    }
    fclosep(ionode,fp);
    if (rdf->nconf <= 0) { pError("rdf : nconf must be > 0\n"); exit(1); }
    rdf->nbins=(int) (rdf->cutgr/rdf->dr)+1;
    rdf->nr=malloc(rdf->nbins*sizeof(*rdf->nr));
    for (size_t igr=0;igr<rdf->nbins;igr++){
        //printf("%d %d\n",igr,ntype);
        for(size_t it1=0;it1<simu->ntype+1;it1++){
            for(size_t it2=0;it2<simu->ntype+1;it2++){
                rdf->nr[igr][it1][it2]=0.0;
            }
        }
    }
    info_rdf(ionode,rdf);
}

void info_rdf(bool ionode, RadialInfo* rdf){
    if (ionode) {
        printlabel(true,"Radial Distribution Function Info");
        printf("resolution of g(r) function   dr        = %.5f \n",rdf->dr);
        printf("reading configuration from TRAJFF\n");
        printf("number of config. in TRAJFF             = %d \n", rdf->nconf );
        printf("number of points in g(r)                = %d \n", rdf->nbins );
        printf("save radial distribution function to file GRTFF\n");
        putchar('\n');
    }
}

void free_rdf(RadialInfo* rdf){
    free(rdf->nr);
}

int rdf_readtraj(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, RadialInfo* rdf){

    printf("inside rdf_readtraj\n");
    FILE* fp=fopenp(ionode, "TRAJFF","r");
    printf("after fopenp %zu %s\n",simu->nion,simu->configname);
    for(size_t ic=0;ic<rdf->nconf;ic++) {
        fprintf(stderr,"\rRadial Distribution : read configuration %zu",ic);
        read_next_traj(ionode, fp, simu, simuCell, ions);
        get_nr(simu, simuCell,ions, rdf);
    }
    fprintf(stderr,"\n");
    fclosep(ionode,fp);
    write_rdf(ionode, simu, simuCell, rdf, types);
    printf("\nwrite GRTFF\n");
    return 0;
}

void write_rdf(bool ionode, Global* simu, Cell* simuCell, RadialInfo* rdf, IonType* types){

    int igr,mp;
    int npairs;
    int it1,it2;
    double rr,vol;
    double (*grr)[NPAIRSMAX];
    //double average_volume;

    npairs=simu->ntype*(simu->ntype+1)/2;
//    fprintf(stderr,"debug : npairs %d ntype %zu\n",npairs,simu->ntype);

    grr=malloc(rdf->nbins*sizeof *grr);
    /* running coordination numbers n_ab(r) = 4 pi rho_b int_0^r g_ab(s) s^2 ds (NRTFF, as mdff) */
    double cn[NPAIRSMAX]={0.0};
    double nb[NPAIRSMAX];
    FILE * fpn = fopen ("NRTFF", "w");
    if (NULL == fpn) {
        pError("opening file :");
        printf(" %s\n","NRTFF");
        exit(-1);
    }
    FILE * fp;
    fp = fopen ("GRTFF", "w");
    if (NULL == fp) {
        pError("opening file :");
        printf(" %s\n","GRTFF");
        exit(-1);
    }

    fprintf(fp,"#                   r           ALL -- ALL");
    for (it1=0;it1<simu->ntype;it1++){
        for(it2=it1;it2<simu->ntype;it2++){
            fprintf(fp,FORMAT_SF(12)"%2s -- %-2s",types[it1].atypit,types[it2].atypit);
        }
    }
    fprintf(fp,"\n");
    nb[0] = (double) (simu->nion - 1);
    mp = 1;
    for (it1=0;it1<simu->ntype;it1++){
        for(it2=it1;it2<simu->ntype;it2++){
            nb[mp] = (double) types[it2].nionit;   /* number of it2 ions around an it1 ion */
            mp++;
        }
    }
    /* same header as GRTFF */
    fprintf(fpn,"#                   r           ALL -- ALL");
    for (it1=0;it1<simu->ntype;it1++){
        for(it2=it1;it2<simu->ntype;it2++){
            fprintf(fpn,FORMAT_SF(12)"%2s -- %-2s",types[it1].atypit,types[it2].atypit);
        }
    }
    fprintf(fpn,"\n");

    /* the last bin is only partly inside cutgr: not written (same as mdff) */
    for (igr=0;igr<rdf->nbins-1;igr++)
    {
        rr  = ((double) igr + 0.5) * rdf->dr;
        vol = 4 * PI * ( rdf->dr * rr * rr + ( pow(rdf->dr,3) ) / 12 );
        //vol = vol / average_volume;  //! only  make sense for trajectory in NPT otherwise the average volume is the current volume ) 
        vol = vol / simuCell->Omega;  //! only  make sense for trajectory in NPT otherwise the average volume is the current volume ) 
        // all - all pairs 
//        fprintf(stderr,"debug : igr %d nr %d\n",igr,rdf->nr[igr][simu->ntype][simu->ntype]);
        grr[igr][0] = ((double) rdf->nr[igr][simu->ntype][simu->ntype])  / ( rdf->nconf * vol * simu->nion * (simu->nion - 1));
        // type pairs
        mp = 1;
        for(it1=0;it1<simu->ntype;it1++){
            for(it2=it1;it2<simu->ntype;it2++){
            if ( mp < 0 || mp > npairs+1 ) {
                pErrorVar("ERROR out of bound of gr in write_rdf %d\n",mp);
            }
            grr[igr][mp] = ( (double) rdf->nr[igr][it1][it2]) / 
                             (double) ( rdf->nconf * vol * types[it1].nionit * types[it2].nionit ); 
        //    fprintf(stderr,"debug mp : %d it1 %d it2 %d\n",mp,it1,it2);
            mp++;
            }
        }
        fprintf(fp,FORMAT_EE(1),rr);
        for (mp=0;mp<npairs+1;mp++) {
            fprintf(fp,FORMAT_EE(1),grr[igr][mp]);
        }
        fprintf(fp,"\n");
        /* vol is the shell volume divided by the cell volume ; r = upper edge of the bin */
        fprintf(fpn,FORMAT_EE(1),rr + 0.5 * rdf->dr);
        for (mp=0;mp<npairs+1;mp++) {
            cn[mp] += grr[igr][mp] * vol * nb[mp];
            fprintf(fpn,FORMAT_EE(1),cn[mp]);
        }
        fprintf(fpn,"\n");
    }
    fclose(fp);
    fclose(fpn);
    free(grr);
}

void get_nr(Global* simu, Cell* simuCell, Ion* ions, RadialInfo* rdf){
  
    size_t ia,ja;
    size_t ita,jta;
    int igr;
    double rijsq , rr ;
    double rxi , ryi , rzi ;
    double rxij , ryij , rzij;
    /***************************************
            cut-off half box
    ****************************************/
    double cut2 = rdf->cutgr * rdf->cutgr; 
    /***************************************
            cartesian to direct
     ***************************************/
    for (size_t ia=0;ia<simu->nion;ia++){
        kardir ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->B ) ;
    }

    for(ia=simu->atomDec->iaStart;ia<simu->atomDec->iaEnd;ia++) {
        ita = ions[ia].typia;
        rxi = ions[ia].rx;
        ryi = ions[ia].ry;
        rzi = ions[ia].rz;
        for (ja=0;ja<simu->nion;ja++) {
            if ( ja != ia ) {  
                jta = ions[ja].typia;
                rxij = rxi - ions[ja].rx;
                ryij = ryi - ions[ja].ry;
                rzij = rzi - ions[ja].rz;
                pbc(&rxij,&ryij,&rzij,simuCell->A);
                rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
            //    printf("debug : %zu %zu\n",ita,jta);
                if ( rijsq < cut2 ) {
                    rr = sqrt(rijsq);
                    igr = (int) (rr / rdf->dr ) ;
                    if ( igr < 0 || igr > rdf->nbins-1 ) {
                        printf("ERROR out of bound of gr in gr_main\n");
                        exit(-1);   
                    } 
                    // all pairs
                    rdf->nr[igr][simu->ntype][simu->ntype]++;
                    rdf->nr[igr][ita][jta]++;
                }
            }
        }
    }
    /***************************************
            direct to cartesian
     ***************************************/
    for (size_t ia=0;ia<simu->nion;ia++){
        dirkar ( &ions[ia].rx , &ions[ia].ry , &ions[ia].rz , simuCell->A ) ;
    }
}
