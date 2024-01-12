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
        !lstatic       =.true.
&end
! ======================================================================
! parameters for the molecular dynamics 
! ======================================================================
&mdtag
        integrator    = 'nve-vv'  ! NVE ensemble velocity verlet
        npas          = 100000      ! number of md steps
        dt            = 0.003    ! time step    [ps]
        temp          = 1.0d0     ! temperature  [K]
        nprint        = 1000       ! printing info each nprint
        fprint        = 1000       ! printing info to OSZIFF
        nequil        = 100000      ! equilibration for nequil steps
        nequil_period = 1         ! period of rescaling 
&end
! ======================================================================
! parameters for the force-field 
! ======================================================================
&non_bondedtag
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
