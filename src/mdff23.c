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
#include "mathff.h"
#include "tt_damp.h"
#include "md.h"
#include "kinetic.h"
#include "mpiff.h"
#include "run_md.h"


/******************************************************************************/
int main(int argc, char *argv[])
{

    time_t startingDate;
    char *pstartingDate;
    startingDate = time(NULL);
    pstartingDate=strdup(asctime(localtime(&startingDate)));

    int myrank=0;
    int numprocs=1;
    bool ionode;
#ifdef MPI
    MPI_Init(&argc, &argv);
    double startingTime;
    startingTime = MPI_Wtime();
    MPI_Comm_rank(MPI_COMM_WORLD,&myrank);
    MPI_Comm_size(MPI_COMM_WORLD,&numprocs);
    ionode=get_ionode(myrank);
    io_node printf("ionode : %d myrank : %d\n",ionode,myrank);
#elif OMP
    double startingTime;
    startingTime = omp_get_wtime();
    ionode=true;
#else
    clock_t startingTime=clock();
    ionode=true;
#endif

    // init random number generator (velocities)
    init_rand(startingDate);

    //main control file name from argv
    char* control_filename;
    if(argc < 2)
    {
        SEPARATOR; 
        io_node printf(COLOR_BLU"Usage :"COLOR_RES" ./mdff23.x <filename>\n");
#ifdef MPI
        MPI_Finalize();
#endif
        exit(1);
    }
    control_filename=argv[1];
    io_node printf("reading param from %s %p\n",control_filename, control_filename);
    io_node printf("Compilation date and time : %s %s\n",__DATE__,__TIME__);
    SEPARATOR; 

    // header output à la MDFF
    headerstdout(ionode,pstartingDate,numprocs);
    
    Cell* simuCell=malloc(sizeof(Cell));
    IonType types[NTYPEMAX];
    size_t nion;
    size_t ntype;
    char configname[MAX_LEN+1];
    //read header gets nion, ntype configname and simuCell from POSFF
    read_header(ionode, "POSFF",&nion, &ntype, configname, simuCell, types);
    // we can now set some global parameters of the simulation
    Global* simu = init_global(ionode,nion,ntype,configname,simuCell,control_filename);
    info_global(ionode,simu);

    // allocate ions and read ions configuration
    Ion * ions=malloc(simu->nion*sizeof(Ion));
    read_config(ionode, "POSFF", simu, simuCell, ions);
    sample_config(ionode,simu,ions,"just after read_config");

    // Atomic decomposision for parallelization
    simu->atomDec=malloc(sizeof(AtomDEC));
    do_split(ionode,simu->nion,numprocs,myrank,simu->atomDec,"atoms");
    //do_split(ionode,kcoul.nk,numprocs,myrank,&kcoul.kptDec,"k-points");

    // read field information
    FieldInfo* field=malloc(sizeof(FieldInfo));
    init_field(ionode,control_filename,simu,field,types);
    field_info(ionode,simu,field,types);
    update_iontype_from_field(ionode,simu,types,ions,field);

    // Thermodynamic quantities
    ThermoInfo* thermo=init_thermo(); 
    // Molecular Dynamics quantities
    MDInfo* md=malloc(sizeof(MDInfo));
    init_md(ionode,control_filename,md,types);

    // if static or npas == 0 : ions do not move
    if ( (simu->lstatic) || ( ! md->npas) )  {

        // verlet
        if (simu->lverletL) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        // init non bonded potential
        // n-m lennard jones potential
        if (field->lnmlj) {
            field->nmlj=malloc(sizeof(NmljInfo));
            init_nmlj(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        // Born-Huggins-Meyer Fumi Tosi Dumping
        if ( (field->lbhmft) || (field->lbhmftd) ) {
            field->bhmftd=malloc(sizeof(BhmftdInfo));
            init_bhmftd(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        // Force/Energy calculation 
        engforce(ionode, simu, simuCell, ions, field, thermo);
        printlabel(ionode, "static properties");
        md->istep=0;
        info_thermo(ionode, 0, NULL, simuCell, simu, field, md, thermo);
        write_config(ionode, "CONTFF", "w", simuCell, simu, types, ions);
    }
    // if radial_distribution functions
    else if (simu->lrdf) {
        printf("not implemented");
        //init_rdf(controlfn);
    }
    // MD run 
    else {
        // print some md information
        info_md(ionode, md);
        // give some velocities to ions according to temperature
        init_velocities(ionode, true, simu, md, ions);

        // same as in static give it a function ... update_field init_field_2 ?
        if (simu->lverletL) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        if (field->lnmlj) {
            field->nmlj=malloc(sizeof(NmljInfo));
            init_nmlj(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        if ( (field->lbhmft) || (field->lbhmftd) ) {
            field->bhmftd=malloc(sizeof(BhmftdInfo));
            init_bhmftd(ionode, control_filename, simu, simuCell, types, field, thermo);
        }
        // let ions dance !
        run_md(ionode, simuCell, simu, field, md, ions, types, thermo);
    }

    // end of main calculation
    info_timing(ionode, startingTime);

    // free some memory
    if (simu->lverletL) {
        if (field->lnonbonded) free_verletlist(field->verlet_nb);
        if (field->lcoulombic) free_verletlist(field->verlet_coul);
    }
    free(thermo);
    free(md);
    free(simu->atomDec);
    if (field->lnmlj) free(field->nmlj);
    if ( (field->lbhmft) || (field->lbhmftd)) free(field->bhmftd);
    free(field);
    free(simuCell);
    free(simu);
    free(pstartingDate);
#ifdef MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
}
