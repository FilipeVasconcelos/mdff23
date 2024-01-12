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
#include "field.h"
#include "nmlj.h"
#include "bhmftd.h"
#include "ewald.h"
#include "mathff.h"
#include "tt_damp.h"
#include "md.h"
#include "thermo.h"
#include "kinetic.h"
#include "mpiff.h"
#include "run_md.h"
#include "radial_distribution.h"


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
    init_zeros_ions(simu->nion, ions);

    read_config(ionode, "POSFF", simu, simuCell, ions, types);
    info_simuCell(ionode, simuCell);

    // Atomic decomposision for parallelization
    simu->atomDec=malloc(sizeof(Dec));
    do_split(ionode,simu->nion,numprocs,myrank,simu->atomDec,"atoms");
    // Thermodynamic quantities
    ThermoInfo* thermo=init_thermo(); 

    FieldInfo* field=malloc(sizeof(FieldInfo));
    // read field information
    init_field(ionode,control_filename,simu,simuCell,field,types,thermo);
    update_iontype_from_field(ionode,simu,types,ions,field);
    if (field->lcoulombic) {
        field->ewald->km->kptDec=malloc(sizeof(Dec));
        do_split(ionode,field->ewald->km->nk,numprocs,myrank,field->ewald->km->kptDec,"k-points");
    }

    // Molecular Dynamics quantities
    MDInfo* md=malloc(sizeof(MDInfo));
    init_md(ionode,control_filename,simu,md,types);

    // if static or npas == 0 : ions do not move
    if ( (simu->lstatic) || ( ! md->npas) )  {

        // verlet
        if (simu->lverletL) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        // Force/Energy calculation 
        engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
        printlabel(ionode, "static properties");
        md->istep=0;
        info_thermo(ionode, 0, NULL, simuCell, simu, field, md, thermo);
        write_config(ionode, "CONTFF", "w", simu, simuCell, types, ions,simu->ftrajff);
    }
    // if radial_distribution functions
    else if (simu->lrdf) {
        RadialInfo* rdf=malloc(sizeof(RadialInfo));
        init_rdf(ionode, control_filename, simu, simuCell, rdf, types);
        rdf_readtraj(ionode, simu, simuCell, ions, types, rdf);
    }
    // MD run 
    else {
        // give some velocities to ions according to temperature
        init_velocities(ionode, false, simu, md, ions, types);
        // let ions dance !
        run_md(ionode, simuCell, simu, field, md, ions, types, thermo);
    }

    // end of main calculation
    info_timing(ionode, startingTime);

    // free some memory
    free(ions);
    free(thermo);
    free_md(md);
    free(md);
    if (simu->lrdf) {
    //    free_rdf(rdf);
    //    free(rdf);
    }
    free(simu->atomDec);
    if (simu->lverletL) {
        if (field->lnonbonded) free_verletlist(field->verlet_nb);
        if (field->lcoulombic) free_verletlist(field->verlet_coul);
    }
    free(simu);
    if (field->lnmlj) free(field->nmlj);
    if ( (field->lbhmft) || (field->lbhmftd)) free(field->bhmftd);
    if (field->lcoulombic) free(field->coul);
    free(field);
    free(simuCell);
    free(pstartingDate);
#ifdef MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
}
