#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "io.h"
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
    FILE* fp=fopenp(ionode, filename,"r");

    while (EOF != fscanf(fp, "%s\n", buffer)) {
        read_double(ionode,fp,buffer,"dr",&rdf->dr);
        read_int(ionode,fp,buffer,"nconf",&rdf->nconf);
    }
    fclosep(ionode,fp);
    rdf->nbins=(int) (rdf->cutgr/rdf->dr)+1;
    rdf->gr=malloc(rdf->nbins*sizeof(*rdf->gr));
    for (size_t igr=0;igr<rdf->nbins;igr++){
        //printf("%d %d\n",igr,ntype);
        for(size_t it1=0;it1<simu->ntype;it1++){
            for(size_t it2=0;it2<simu->ntype;it2++){
                rdf->gr[igr][it1][it2]=0.0;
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
        printf("save radial distribution function to file RDFFF\n");
        putchar('\n');
    }
}

void free_rdf(RadialInfo* rdf){
    free(rdf->gr);
}

int rdf_readtraj(bool ionode, Global* simu, Cell* simuCell, Ion* ions, IonType* types, RadialInfo* rdf){

    FILE* fp=fopenp(ionode, "TRAJFF","r");
    for(size_t ic=0;ic<rdf->nconf;ic++) {
        printf("\rread conf %zu",ic);
        read_next_traj(fp,simu,ions);
//        sample_config(ionode, simu, ions, "radial distibution");
        get_gr(simu, simuCell,ions, rdf);
    }
    //closing TRAJFF 
    fclosep(ionode,fp);

    write_rdf(ionode, simu, simuCell, rdf, types);
    printf("\nwrite RDFFF\n");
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

    grr=malloc(rdf->nbins*sizeof *grr);
    FILE * fp;
    fp = fopen ("RDFFF", "w");
    if (NULL == fp) {
        pError("opening file :");
        printf(" %s\n","RDFFF");
        exit(-1);
    }

    for (igr=0;igr<rdf->nbins;igr++)
    {
        rr  = ((double) igr+0.5)*rdf->dr;
        vol = 4 * PI * ( rdf->dr * rr * rr + ( pow(rdf->dr,3) ) / 12 );
        //vol = vol / average_volume;  //! only  make sense for trajectory in NPT otherwise the average volume is the current volume ) 
        vol = vol / simuCell->Omega;  //! only  make sense for trajectory in NPT otherwise the average volume is the current volume ) 
        // all - all pairs 
        grr[igr][0] = ((double) rdf->gr[igr][0][0]) / ( rdf->nconf * vol * simu->nion * simu->nion );
        //grr ( 0 , igr ) = REAL ( gr ( 0 , 0 , igr ) ) / ( ngr * vol * natm * natm )
        // type pairs
        mp = 1;
        for(it1=0;it1<simu->ntype;it1++){
            for(it2=0;it2<simu->ntype;it2++){
//#ifdef debug
//       io_node WRITE ( stdout , '(a,3i5)' ) 'debug ( pair ) : ', mp , it1 , it2
//#endif        
            if ( mp < 0 || mp > npairs ) {
                pError("ERROR out of bound of gr in write_rdf");
            }
            //nr[mp] = it1;          
            grr[igr][mp] = ( (double) rdf->gr[igr][it1][it2]) / 
                             (double) ( rdf->nconf * vol * types[it1].nionit * types[it2].nionit ); 
            //grr ( mp , igr ) = REAL ( gr ( it1 , it2 , igr ) ) / REAL ( ngr * vol * natmi ( it1 ) * natmi ( it2 ) )  
            mp++;
            }
        }
        fprintf(fp,FORMAT_EE(1),rr);
        for (mp=0;mp<npairs+1;mp++) {
            fprintf(fp,FORMAT_EE(1),grr[igr][mp]);
        }
        fprintf(fp,"\n");
/*
      if ( ionode ) then
#ifdef GFORTRAN
        WRITE ( kunit_GRTFF ,'(8e20.10)') rr , ( grr ( mp , igr ) , mp = 0 , npairs ) 
        WRITE ( kunit_NRTFF ,'(8e20.10)') rr , ( REAL ( grr ( mp , igr ) , kind = dp ) * 4.0_dp * pi * rr * rr * REAL ( natmi(nr(mp)) * vol , kind = dp ) , mp = 0 , npairs )
#else
        WRITE ( kunit_GRTFF ,'(<npairs+2>e20.10)') rr , ( grr ( mp , igr ) , mp = 0 , npairs ) 
        WRITE ( kunit_NRTFF ,'(<npairs+2>e20.10)') rr , ( REAL ( grr ( mp , igr ) , kind = dp ) * 4.0_dp * pi * rr * rr * REAL ( natmi(nr(mp)) * vol , kind = dp) , mp = 0 , npairs )
#endif
*/
    }
    free(grr);
}

void get_gr(Global* simu, Cell* simuCell, Ion* ions, RadialInfo* rdf){
  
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
                //printf("%f %f %f\n",rx[ja],ry[ja],rz[ja]);
                pbc(&rxij,&ryij,&rzij,simuCell->A);
                rijsq = rxij * rxij + ryij * ryij + rzij * rzij;
                if ( rijsq < cut2 ) {
                    rr = sqrt(rijsq);
                    igr = (int) (rr / rdf->dr ) ;
                    if ( igr < 0 && igr > rdf->nbins-1 ) {
                        printf("ERROR out of bound of gr in gr_main");
                        exit(-1);   
                    } 
                    // all pairs
                    //printf("%d %d %d %d %d\n",igr,ita,jta,gr[igr][0][0],gr[igr][ita][jta]);
                    rdf->gr[igr][0][0]++;
                    rdf->gr[igr][ita][jta]++;
//!          gr ( 0    , 0   , igr ) = gr ( 0   ,   0 , igr ) + 1 
//!          gr ( ita  , jta , igr ) = gr ( ita , jta , igr ) + 1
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
