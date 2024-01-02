#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <signal.h>
#ifdef MPI
#include <mpi.h>
#endif
#ifdef OMP
#include <omp.h>
#endif
#include "io.h"
#include "cell.h"
#include "global.h"
#include "timing.h"
#include "colors.h"
#include "config.h"
#include "thermo.h"
#include "field.h"
#include "nmlj.h"
#include "bhmftd.h"
#include "tt_damp.h"
#include "md.h"
#include "kinetic.h"
#include "mpiff.h"
#include "run_md.h"



/******************************************************************************/
int main(int argc, char *argv[])
{

    time_t startingDate, finishingDate;
    char *pstartingDate, *pfinishingDate;
    startingDate = time(NULL);
    pstartingDate=strdup(asctime(localtime(&startingDate)));

    int myrank;
    int numprocs;
    bool ionode;
#ifdef MPI
    MPI_Init(&argc, &argv);
    double startingTime, finishingTime;
    startingTime = MPI_Wtime();
    MPI_Comm_rank(MPI_COMM_WORLD,&myrank);
    MPI_Comm_size(MPI_COMM_WORLD,&numprocs);
    ionode=get_ionode(myrank);
    io_node printf("ionode : %d myrank : %d\n",ionode,myrank);
#elif OMP
    double startingTime,finishingTime;
    startingTime = omp_get_wtime();
    ionode=true;
#else
    clock_t startingTime=clock();
    ionode=true;
#endif
    // init random number generator (velocities)
    //init_rand(startingDate);
    // main constants of the code
    //gen_constants();

    if(argc < 2)
    {
        SEPARATOR; 
        io_node printf(BLU"Usage :"RES" ./mdff23.x <filename>\n");
        int error=1;
#ifdef MPI
        MPI_Finalize();
#endif
        exit(error);
    }
    char* control_filename;
    control_filename=argv[1];
    io_node printf("reading param from %s %p\n",control_filename, control_filename);
    io_node printf("Compilation date and time : %s %s\n",__DATE__,__TIME__);
    SEPARATOR; 
    //main control file

    // header output à la MDFF
    headerstdout(pstartingDate,numprocs,ionode);
    
    Cell* simuCell=malloc(sizeof(Cell));
    IonType types[NTYPEMAX];
    
    //read header gets nion, ntype configname and simuCell from POSFF
    size_t nion;
    size_t ntype;
    char configname[MAX_LEN+1];
    read_header(ionode, "POSFF",&nion, &ntype, configname, simuCell, types);
    // we can now set some global parameters of the simulation
    Global* simu = init_global(ionode,nion,ntype,configname,simuCell,control_filename);
    info_global(ionode,simu);

    // allocate ions and read configuration
    Ion * ions=malloc(simu->nion*sizeof(Ion));
    read_config(ionode, "POSFF", simu, simuCell, ions);
    sample_config(ionode,simu,ions,"just ager read_config");

    simu->atomDec=malloc(sizeof(AtomDEC));
    do_split(ionode,simu->nion,numprocs,myrank,simu->atomDec,"atoms");
    //do_split(ionode,kcoul.nk,numprocs,myrank,&kcoul.kptDec,"k-points");

    // read field information
    FieldInfo* field=malloc(sizeof(FieldInfo));
    init_field(ionode,control_filename,simu,field,types);
    field_info(ionode,simu,field,types);
    update_iontype_from_field(ionode,simu,types,ions,field);

    ThermoInfo* thermo=init_thermo(); 
    MDInfo* md=malloc(sizeof(MDInfo));

    int npas;
    npas=get_int_control(ionode, control_filename, "npas");
    printf("ddddd %d\n",npas);
    if ( (simu->lstatic) || ( ! npas ) )  {

        printf("npas tmp %d\n",npas);
        if (simu->lverletL) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        if (field->lnmlj) {
            field->nmlj=malloc(sizeof(NmljInfo));
            init_nmlj(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        if ( (field->lbhmft) || (field->lbhmftd) ) {
            field->bhmftd=malloc(sizeof(BhmftdInfo));
            init_bhmftd(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        engforce(ionode, simu, simuCell, ions, field, thermo);
        printlabel(ionode, "static properties");
        md->istep=0;
        info_thermo(ionode, 0, NULL, simuCell, simu, field, md, thermo);
        write_config(ionode, "CONTFF", "w", simuCell, simu, types, ions);
    }
    else {
        // read MD information
        init_md(ionode,control_filename,md,types);
        info_md(ionode, md);
        init_velocities(ionode, true, simu, md, ions);
        if (simu->lverletL) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        if (field->lnmlj) {
            field->nmlj=malloc(sizeof(NmljInfo));
            init_nmlj(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        if ( (field->lbhmft) || (field->lbhmftd) ) {
            field->bhmftd=malloc(sizeof(BhmftdInfo));
            init_bhmftd(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        run_md(ionode, simuCell, simu, field, md, ions, types, thermo);
    }
    
    /*
    // parallelization atom decomposition
    // verlet list
    if (lverletL) check_verletlist();
    if ( !lstatic && !lrdf ) {
        //lets give ions some velocities
        // main md function
    }
    else if (lstatic) {
        e_kin=calc_kin();
        io_node printf("  static properties\n");
        // energie, force and pressure 
        engforce();
        if(ionode){
            SEPARATOR;
            printf("  properties at t=0\n");
            SEPARATOR;
            putchar('\n');
            write_config("CONTFF",'w');
            info_thermo(0,NULL);
        }
    }
    else if (lrdf) {
        init_rdf(controlfn);
    }
    */
    info_timing(ionode);
    finishingDate = time(NULL);
    pfinishingDate=strdup(asctime(localtime(&finishingDate)));
    if (ionode) {
        printf("\n");
        SEPARATOR;
#ifdef MPI
        finishingTime = MPI_Wtime();
        double elapsedTime=finishingTime-startingTime;
#elif OMP
        finishingTime = omp_get_wtime();
        double elapsedTime=finishingTime-startingTime;
#else
        double elapsedTime=((double) clock()-startingTime)/CLOCKS_PER_SEC;
#endif
        printf("Elapsed time : %5.3f (s)\n", elapsedTime );
        printf("Date         : %s", pfinishingDate);
    }

    if (simu->lverletL) {
        if (field->lnonbonded) free_verletlist(field->verlet_nb);
        if (field->lcoulombic) free_verletlist(field->verlet_coul);
    }
    free(thermo);
    free(md);
    free(simu->atomDec);
    free(field);
    free(simuCell);
    free(simu);
    free(pstartingDate);
    free(pfinishingDate);
#ifdef MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
}
