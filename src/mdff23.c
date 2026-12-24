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
#include "control.h"
#include "cell.h"
#include "global.h"
#include "timing.h"
#include "colors.h"
#include "config.h"
#include "field.h"
#include "nmlj.h"
#include "restart.h"
#include "bmhftd.h"
#include "ewald.h"
#include "mathff.h"
#include "tt_damp.h"
#include "md.h"
#include "thermo.h"
#include "kinetic.h"
#include "mpiff.h"
#include "run_md.h"
#include "radial_distribution.h"
#include "vib.h"
#include "optimisation.h"
#include "efg.h"
#include "vois1.h"
#include "distance.h"


/******************************************************************************/
int main(int argc, char *argv[])
{

    //Date Info
    time_t startingDate;
    char *pstartingDate;
    startingDate = time(NULL);
    pstartingDate=strdup(asctime(localtime(&startingDate)));

    //Proc Info
    int myrank=0;
    int numprocs=1;
    bool ionode;

    // Starting Timing for MPI/OMP/time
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
    io_node printf("Compilation date and time : %s %s\n",__DATE__,__TIME__);
    SEPARATOR; 

    // header output à la MDFF
    headerstdout(ionode,pstartingDate,numprocs);
    
    Cell* simuCell=malloc(sizeof(Cell));
    IonType types[NTYPEMAX];
    size_t nion;
    size_t ntype;
    char configname[MAX_LEN+1];

    // stop on an unknown keyword before anything is read
    check_control(ionode, control_filename);
    Global* simu = init_global(ionode, control_filename);

    // init random number generator (velocities, csvr)
    // seed given in the control file => reproducible runs
    // otherwise seed from the clock (changes at each run)
    // same seed on every MPI process (taken from rank 0)
    struct timespec now;
    clock_gettime(CLOCK_REALTIME, &now);
    unsigned int seed = simu->lseed ? (unsigned int) simu->seed
                                    : (unsigned int) (now.tv_sec ^ now.tv_nsec);
#ifdef MPI
    MPI_Bcast(&seed, 1, MPI_UNSIGNED, 0, MPI_COMM_WORLD);
#endif
    init_rand(seed);
    if (ionode) {
        if (simu->lseed) printf("seed                            : %u (fixed, control file)\n", seed);
        else             printf("seed                            : %u (random, from clock)\n", seed);
    }
    // electric field gradient of given configurations : TRAJFF or EFGALL (lefg_restart)
    EfgInfo* efg=NULL;
    if (simu->lefg) {
        efg=malloc(sizeof(EfgInfo));
        init_efg(ionode, control_filename, efg);
    }
    //read header to gets nion, ntype configname and simuCell 
    if ( (simu->lmd) || (simu->lstatic) || (simu->ldist) ) 
    {
        //from POSFF
        read_header(ionode, "POSFF", &nion, &ntype, configname, simuCell, types);
    }
    else if (simu->lefg)
    {
        read_header(ionode, efg->lefg_restart ? "EFGALL" : "TRAJFF", &nion, &ntype, configname, simuCell, types);
    }
    else if ( (simu->lopt) || (simu->lrdf) || (simu->lvois1) ) 
    {
        //from TRAJFF
        read_header(ionode, "TRAJFF", &nion, &ntype, configname, simuCell, types);
    }
    else if (simu->lvib)
    {
        //from ISCFF (as mdff)
        read_header(ionode, "ISCFF", &nion, &ntype, configname, simuCell, types);
    }
    // we can now set some global parameters of the simulation
    set_global(simu,nion,ntype,configname,simuCell);
    info_global(ionode,simu);

    // allocate ions and read ions configuration
    Ion* ions=malloc(simu->nion*sizeof(Ion));
    init_zeros_ions(simu->nion, ions);
    // read configuration 
    if ( (simu->lmd) || (simu->lstatic) || (simu->ldist) ) 
    {
        //from POSFF 
        read_config(ionode, "POSFF", simu, simuCell, ions, types);
    }
    else if ( (simu->lopt) || (simu->lrdf) || (simu->lvois1) || ( (simu->lefg) && (!efg->lefg_restart) ) ) 
    {
        //from TRAJFF
        read_config(ionode, "TRAJFF", simu, simuCell, ions, types);
    }
    else if (simu->lefg)
    {
        /* lefg_restart : only the types of the ions are needed (EFGALL) */
        update_typeinfo_on_ion(simu, types, ions);
        for (size_t ia=0;ia<simu->nion;ia++) strcpy(ions[ia].atypia, types[ions[ia].typia].atypit);
    }
    else if (simu->lvib)
    {
        read_config(ionode, "ISCFF", simu, simuCell, ions, types);
    }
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

    MDInfo* md=calloc(1,sizeof(MDInfo));
    if ( (simu->lmd) || (simu->lstatic) ) 
    {
        // Molecular Dynamics quantities 
        init_md(ionode,control_filename,simu,md,types);
    }
    // Static run // Energy & Forces  
    if ( simu->lstatic )  
    {
        // verlet
        if (simu->lverletList) gen_pbc_verletlist(ionode, simu, simuCell, ions, field);
        // Force/Energy calculation 
        engforce(ionode, simu, simuCell, ions, types, field, md, thermo);
        info_thermo (ionode, 0, 0, NULL, simuCell, simu, field, md, thermo);
        write_config(ionode, "CONTFF", "w", simu, simuCell, types, ions,simu->ftrajff, 0, CONTFF, simu->coordff);
    }
    // Molecular dynamics run 
    else if (simu->lmd) 
    {
        // give some velocities to ions according to temperature
        if (md->full_restart) read_restart_state(ionode, simu, ions, md);
        else if ( (md->temp == 0.0) && (simu->fposff > 0) ) {
            /* as mdff : temp = 0 and velocities in POSFF (rvn/rvf) => keep them */
            double T = calc_temp(simu->nion, calc_kin(simu->nion, ions));
            if (ionode) printf("velocities from POSFF kept (temp = 0), input temperature = %.4f K\n", T);
        }
        else init_velocities(ionode, false, simu, md, ions, types, thermo);
        // let ions dance !
        run_md(ionode, simuCell, simu, field, md, ions, types, thermo);
    }
    // distances between the ions of POSFF
    else if (simu->ldist)
    {
        distance_tab(ionode, simu, simuCell, ions);
        write_config(ionode, "CONTFF", "w", simu, simuCell, types, ions,simu->ftrajff, 0, CONTFF, simu->coordff);
    }
    // radial_distribution functions calculation
    else if (simu->lrdf) 
    {
        RadialInfo* rdf=malloc(sizeof(RadialInfo));
        init_rdf(ionode, control_filename, simu, simuCell, rdf, types);
        rdf_readtraj(ionode, simu, simuCell, ions, types, rdf);
    }
    else if (simu->lvois1)
    {
        VoisInfo* vois=malloc(sizeof(VoisInfo));
        init_vois1(ionode, control_filename, simu, vois);
        vois1_main(ionode, simu, simuCell, ions, types, vois);
        free(vois);
    }
    else if (simu->lvib)
    {
        VibInfo* vib=malloc(sizeof(VibInfo));
        init_vib(ionode, control_filename, vib);
        vib_main(ionode, simu, simuCell, ions, types, field, vib);
        free(vib);
    }
    else if (simu->lefg)
    {
        efg_main(ionode, simu, simuCell, ions, types, field, md, thermo, efg);
        free(efg);
    }
    else if (simu->lopt)
    {
        OptInfo* opt=malloc(sizeof(OptInfo));
        init_opt(ionode, control_filename, opt);
        opt_main(ionode, simu, simuCell, ions, types, field, md, thermo, opt);
    }

    // end of main calculation
    info_timing(ionode, startingTime, simu->ntimers, simu->timers);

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
    if (simu->lverletList) {
        if (field->lnonbonded) free_verletlist(field->verlet_nb);
        if (field->lcoulombic) free_verletlist(field->verlet_coul);
    }
    free(simu);
    if (field->lnmlj) free(field->nmlj);
    if ( (field->lbmhft) || (field->lbmhftd)) free(field->bmhftd);
    if (field->lmorse) free(field->morse);
    if (field->lcoulombic) {
        free(field->ewald->km->kptDec);
        free_ewald(field->ewald);
        free(field->ewald);
        if (field->coul->lpim) {
            free(field->pim);
        }
        free(field->coul);
    }
    free(field);
    free(simuCell);
    free(pstartingDate);
#ifdef MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
}
