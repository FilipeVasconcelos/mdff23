!#Example 1: LJ fcc structure at low temperature
! ======================================================================
! main parameters
! ======================================================================
&controltag
        calc          = 'md'      ! md calculation
        lnmlj         = .true.    ! switch on lj potential
        cutshortrange = 2.5d0     ! lj short range cut off
        lvnlist       = .false.
        lreduced      =.true.
        lreducedN     =.true.
        itraj_start   = __TSTART__ 
        itraj_period  = __TPERIOD__
        itraj_format  = 1
        ltraj         = __LTRAJ__ 
        posff_data    = __FPOSFF__

&end
! ======================================================================
! parameters for the molecular dynamics 
! ======================================================================
&mdtag
        integrator    = 'nve-vv'  ! NVE ensemble velocity verlet
        npas          = __NPAS__      ! number of md steps
        dt            = 0.001    ! time step    [ps]
        temp          = 1.0d0     ! temperature  [K]
        nprint        = 1000     ! printing info each nprint
        fprint        = 1000       ! printing info to OSZIFF
        nequil        = __NEQUIL__      ! equilibration for nequil steps
        nequil_period = 1         ! period of rescaling 
&end
! ======================================================================
! parameters for the force-field 
! ======================================================================
&non_bondedtag
        ctrunc        ='linear'
        epslj(1,1)    = 1.0 
        sigmalj(1,1)  = 1.0
        epslj(1,2)    = 1.5 
        sigmalj(1,2)  = 0.8
        epslj(2,2)    = 0.5 
        sigmalj(2,2)  = 0.88
&end
&fieldtag
        mass          = 1.0       ! in atomic mass unit
&end
