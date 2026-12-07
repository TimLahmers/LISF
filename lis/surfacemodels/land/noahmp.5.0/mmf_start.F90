subroutine mmf_start(n)
    use LIS_coreMod
    use LIS_logMod
    use NoahMP50_lsmMod
    use NoahmpDriverMainMod
    use NoahmpIOVarType
    use NoahmpGroundwaterInitMod
    !use LIS_historyMod, only: LIS_gather_masterproc_2d_local_to_global, &
    !                          LIS_scatter_global_to_local_grid
    use LIS_mpiMod
    use LIS_logMod, only     : LIS_logunit
    implicit none 
    integer :: i,j
    integer :: n, row, col, t, l, ridx, cidx, ierr
    real :: wtddt 
   ! SW, MMF 
    integer, allocatable,dimension(:,:) :: isltyp, ivgtyp
    !real, allocatable :: fdepth(:,:)
    real, allocatable,dimension(:,:) ::  fdepth, topo , area, rechclim, rivercond, &
                                        zwt, riverbed, eqzwt, pexp, smcwtdxy, &
                                        deeprechxy, rechxy, qslatxy, qrfsxy, qspringsxy  
    real, allocatable,dimension(:,:,:) :: smois, sh2o, smoiseq
#if (defined SPMD)
    integer, allocatable, dimension(:,:) :: gisltyp, givgtyp
    real, allocatable, dimension(:,:) :: gfdepth, gtopo , garea, grechclim, grivercond, &
                                         gzwt, griverbed, geqzwt, gpexp, gsmcwtdxy, &
                                         gdeeprechxy, grechxy, gqslatxy, gqrfsxy, gqspringsxy
    real, allocatable,dimension(:,:,:) :: gsmois, gsh2o, gsmoiseq
#endif
    wtddt = int(LIS_rc%ts/60) ! in minutes? 

    allocate(isltyp(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(ivgtyp(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(fdepth(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(topo(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(area(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(rechclim(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(rivercond(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(zwt(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(riverbed(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(eqzwt(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(pexp(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(smcwtdxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(deeprechxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(rechxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(qslatxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(qrfsxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(qspringsxy(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(smois(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, 1:NOAHMP50_struc(n)%nsoil, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(sh2o(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, 1:NOAHMP50_struc(n)%nsoil, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    allocate(smoiseq(NOAHMP50_struc(n)%col_min:NOAHMP50_struc(n)%col_max, 1:NOAHMP50_struc(n)%nsoil, NOAHMP50_struc(n)%row_min:NOAHMP50_struc(n)%row_max))
    
    do row=NOAHMP50_struc(n)%row_min, NOAHMP50_struc(n)%row_max
        do col=NOAHMP50_struc(n)%col_min, NOAHMP50_struc(n)%col_max
            t = NOAHMP50_struc(n)%rct_idx(col,row)  ! rct_idx is col x row TML
            if(t .ne. LIS_rc%udef) then
                isltyp(col,row) = NOAHMP50_struc(n)%noahmp50(t)%soiltype
                ivgtyp(col,row) = NOAHMP50_struc(n)%noahmp50(t)%vegetype
            else
                isltyp(col,row) = NOAHMP50_struc(n)%soil2d(col,row) ! soil2d is col x row TML
                ivgtyp(col,row) = NOAHMP50_struc(n)%vege2d(col,row) ! vege2d is col x row TML
            endif
            smois(col,:,row) = NOAHMP50_struc(n)%init_smc(:)
            sh2o(col,:,row) = NOAHMP50_struc(n)%init_smc(:)
            smoiseq(col,:,row) = 0.0
        enddo
    enddo
    !!! 2-D, MMF, SW
    do row=NOAHMP50_struc(n)%row_min, NOAHMP50_struc(n)%row_max
        do col=NOAHMP50_struc(n)%col_min, NOAHMP50_struc(n)%col_max
            ridx = row - NOAHMP50_struc(n)%row_min + 1
            cidx = col - NOAHMP50_struc(n)%col_min + 1
            fdepth(col,row)    = NOAHMP50_struc(n)%fdepth(cidx, ridx)
            topo(col,row)      = NOAHMP50_struc(n)%topo(cidx, ridx)
            area(col,row)      = NOAHMP50_struc(n)%area(cidx, ridx)
            riverbed(col,row)  = NOAHMP50_struc(n)%riverbed(cidx, ridx)
            eqzwt(col,row)     = NOAHMP50_struc(n)%eqzwt(cidx, ridx)
            rivercond(col,row) = NOAHMP50_struc(n)%rivercond(cidx, ridx)
            rechclim(col,row)  = NOAHMP50_struc(n)%rechclim(cidx, ridx)
            pexp(col,row)      = 1.0
        enddo
    enddo

    !print*, 'mmf_start INIT VARIABLES: '
    !print*, 'SMC-1 = ',smois(18,1,12)
    !print*, 'SMC-2 = ',smois(18,2,12)
    !print*, 'SMC-3 = ',smois(18,3,12)
    !print*, 'SMC-4 = ',smois(18,4,12)
    !print*, 'SMCWTD = ',smcwtdxy(18,12)
    !print*, 'EQWTD = ',eqzwt(18,12)
    !print*, 'WTD = ',zwt(18,12)

!#if (defined SPMD)
!    write(LIS_logunit,*) "[ERR] MMF Initialization for Noah-MP 5.0 Does not Support Parallelization"
!    call LIS_endrun()  
!
!    if ( LIS_masterproc ) then
!        ! Allocate global in and inout variables
!        write(LIS_logunit,*) "[INFO] Allocating Arrays for MMF Init."
!        allocate(gisltyp(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(givgtyp(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gfdepth(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gtopo(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(griverbed(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(geqzwt(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gpexp(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(garea(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gzwt(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gsmcwtdxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gdeeprechxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(grechxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gqslatxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gqrfsxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gqspringsxy(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(grechclim(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!        allocate(gsmois(LIS_rc%gnc(n), NOAHMP50_struc(n)%nsoil, LIS_rc%gnr(n)))
!        allocate(gsh2o(LIS_rc%gnc(n), NOAHMP50_struc(n)%nsoil, LIS_rc%gnr(n)))
!        allocate(gsmoiseq(LIS_rc%gnc(n), NOAHMP50_struc(n)%nsoil, LIS_rc%gnr(n)))
!    else
        ! Allocate dummy "global" in and inout variables
!        write(LIS_logunit,*) "[INFO] Allocating Dummy Arrays for MMF Init."
!        allocate(gisltyp(1,1))
!        allocate(givgtyp(1,1))
!        allocate(gfdepth(1,1))
!        allocate(gtopo(1,1))
!        allocate(griverbed(1,1))
!        allocate(geqzwt(1,1))
!        allocate(gpexp(1,1))
!        allocate(garea(1,1))
!        allocate(gzwt(1,1))
!        allocate(gsmcwtdxy(1,1))
!        allocate(gdeeprechxy(1,1))
!        allocate(grechxy(1,1))
!        allocate(gqslatxy(1,1))
!        allocate(gqrfsxy(1,1))
!        allocate(gqspringsxy(1,1))
!        allocate(grechclim(1,1))
!        allocate(gsmois(1,1,1))
!        allocate(gsh2o(1,1,1))
!        allocate(gsmoiseq(1,1,1))
!    endif

    !TML ADD GATHER CALL HERE...
    ! Gather in and inout variables
!    write(LIS_logunit,*) "[INFO] Gathering Arrays for MMF Init."
!    write(LIS_logunit,*) "[INFO] Gathering Array: isltyp"
!    call LIS_gather_masterproc_2d_local_to_global(n, isltyp, gisltyp)
!    write(LIS_logunit,*) "[INFO] Gathering Array: ivgtyp"
!    call LIS_gather_masterproc_2d_local_to_global(n, ivgtyp, givgtyp)
!    write(LIS_logunit,*) "[INFO] Gathering Array: fdepth"
!    call LIS_gather_masterproc_2d_local_to_global(n, fdepth, gfdepth)
!    write(LIS_logunit,*) "[INFO] Gathering Array: topo"
!    call LIS_gather_masterproc_2d_local_to_global(n, topo, gtopo)
!    call LIS_gather_masterproc_2d_local_to_global(n, riverbed, griverbed)
!    call LIS_gather_masterproc_2d_local_to_global(n, eqzwt, geqzwt)
!    call LIS_gather_masterproc_2d_local_to_global(n, pexp, gpexp)
!    call LIS_gather_masterproc_2d_local_to_global(n, area, garea)
!    call LIS_gather_masterproc_2d_local_to_global(n, zwt, gzwt)
!    call LIS_gather_masterproc_2d_local_to_global(n, smcwtdxy, gsmcwtdxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, deeprechxy, gdeeprechxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, rechxy, grechxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, qslatxy, gqslatxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, qrfsxy, gqrfsxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, qspringsxy, gqspringsxy)
!    call LIS_gather_masterproc_2d_local_to_global(n, rechclim, grechclim)
!    call LIS_gather_masterproc_2d_local_to_global(n, smois(:,1,:), gsmois(:,1,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smois(:,2,:), gsmois(:,2,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smois(:,3,:), gsmois(:,3,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smois(:,4,:), gsmois(:,4,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, sh2o(:,1,:), gsh2o(:,1,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, sh2o(:,2,:), gsh2o(:,2,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, sh2o(:,3,:), gsh2o(:,3,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, sh2o(:,4,:), gsh2o(:,4,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smoiseq(:,1,:), gsmoiseq(:,1,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smoiseq(:,2,:), gsmoiseq(:,2,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smoiseq(:,3,:), gsmoiseq(:,3,:))
!    call LIS_gather_masterproc_2d_local_to_global(n, smoiseq(:,4,:), gsmoiseq(:,4,:))
!
!    if ( LIS_masterproc ) then
!        ! Allocate out variables
!        write(LIS_logunit,*) "[INFO] Allocating Output Arrays for MMF Init."
!        allocate(grivercond(LIS_rc%gnc(n), LIS_rc%gnr(n)))
!    else
!        ! Allocate dummy "global" output variables
!        write(LIS_logunit,*) "[INFO] Allocating Dummy Output Arrays for MMF Init."
!        allocate(grivercond(1,1))
!    endif
!
!    if ( LIS_masterproc ) then
!    write(LIS_logunit,*) "[INFO] Initialization Groundwater for MMF."

    !write(*,*) "mmf_start GROUNDWATER VARIABLES: "
    !do i = 50,60
    !    write(*,*) "EQWTD(",i,",35) = ",geqzwt(i,35)
    !enddo
    !do j = 30,40
    !    write(*,*) "EQWTD(55,",j,") = ",geqzwt(55,j)
    !enddo
    !do i = 50,60
    !    write(*,*) "ISLTYP(",i,",35) = ",gisltyp(i,35)
    !enddo
    !do j = 30,40
    !    write(*,*) "ISLTYP(55,",j,") = ",gisltyp(55,j)
    !enddo

!    call  groundwater_init (noahmp50_struc(n)%nsoil,  & !nsoil ,
!                            noahmp50_struc(n)%sldpth, & !dzs,
!                            gisltyp, givgtyp, wtddt ,    &
!                            gfdepth, gtopo, griverbed, geqzwt, grivercond, gpexp , garea ,gzwt , &
!                            gsmois,gsh2o, gsmoiseq, gsmcwtdxy, gdeeprechxy, grechxy ,  &
!                            gqslatxy, gqrfsxy, gqspringsxy,                  &
!                            grechclim  ,                                   &
!                            1,             & !ids,
!                            LIS_rc%gnc(n), & !ide, +1 for test
!                            1,             & !jds,
!                            LIS_rc%gnr(n), & !jde,
!                            1, 1,          & !kds,kde,
!                            1,             & !ims,
!                            LIS_rc%gnc(n), & !ime,
!                            1,             & !jms,
!                            LIS_rc%gnr(n), & !jme,
!                            1, 1,          & !kms,kme,
!                            1,             & !ips,
!                            LIS_rc%gnc(n), & !ipe,
!                            1,             & !jps,
!                            LIS_rc%gnr(n), & !jpe,
!                            1,1,           & !kps,kpe,
!                            1,             & !its,
!                            LIS_rc%gnc(n), & !ite,
!                            1,             & !jts,
!                            LIS_rc%gnr(n), & !jte,
!                            1,1)             !kts,kte
!    endif
!    write(LIS_logunit,*) "[INFO] Waiting for MMF Processors."
!    call MPI_Barrier(LIS_MPI_COMM, ierr)

!    ! Scatter out and inout variables
!    write(LIS_logunit,*) "[INFO] Scattering MMF Init. Arrays."
!    call LIS_scatter_global_to_local_grid(n, gpexp, pexp)
!    call LIS_scatter_global_to_local_grid(n, geqzwt, eqzwt)
!    call LIS_scatter_global_to_local_grid(n, griverbed, riverbed)
!    call LIS_scatter_global_to_local_grid(n, gzwt, zwt)
!    call LIS_scatter_global_to_local_grid(n, gsmcwtdxy, smcwtdxy)
!    call LIS_scatter_global_to_local_grid(n, gdeeprechxy, deeprechxy)
!    call LIS_scatter_global_to_local_grid(n, grechxy, rechxy)
!    call LIS_scatter_global_to_local_grid(n, gqslatxy, qslatxy)
!    call LIS_scatter_global_to_local_grid(n, gqrfsxy, qrfsxy)
!    call LIS_scatter_global_to_local_grid(n, gqspringsxy, qspringsxy)
!    call LIS_scatter_global_to_local_grid(n, gsmois(:,1,:), smois(:,1,:))
!    call LIS_scatter_global_to_local_grid(n, gsmois(:,2,:), smois(:,2,:))
!    call LIS_scatter_global_to_local_grid(n, gsmois(:,3,:), smois(:,3,:))
!    call LIS_scatter_global_to_local_grid(n, gsmois(:,4,:), smois(:,4,:))
!    call LIS_scatter_global_to_local_grid(n, gsh2o(:,1,:), sh2o(:,1,:))
!    call LIS_scatter_global_to_local_grid(n, gsh2o(:,2,:), sh2o(:,2,:))
!    call LIS_scatter_global_to_local_grid(n, gsh2o(:,3,:), sh2o(:,3,:))
!    call LIS_scatter_global_to_local_grid(n, gsh2o(:,4,:), sh2o(:,4,:))
!    call LIS_scatter_global_to_local_grid(n, gsmoiseq(:,1,:), smoiseq(:,1,:))
!    call LIS_scatter_global_to_local_grid(n, gsmoiseq(:,2,:), smoiseq(:,2,:))
!    call LIS_scatter_global_to_local_grid(n, gsmoiseq(:,3,:), smoiseq(:,3,:))
!    call LIS_scatter_global_to_local_grid(n, gsmoiseq(:,4,:), smoiseq(:,4,:))
!    call LIS_scatter_global_to_local_grid(n, grivercond, rivercond)
!
!    ! Deallocate temporary global variables
!    deallocate(gisltyp)
!    deallocate(givgtyp)
!    deallocate(gfdepth)
!    deallocate(gtopo)
!    deallocate(griverbed)
!    deallocate(geqzwt)
!    deallocate(grivercond)
!    deallocate(gpexp)
!    deallocate(garea)
!    deallocate(gzwt)
!    deallocate(gsmcwtdxy)
!    deallocate(gdeeprechxy)
!    deallocate(grechxy)
!    deallocate(gqslatxy)
!    deallocate(gqrfsxy)
!    deallocate(gqspringsxy)
!    deallocate(grechclim)
!    deallocate(gsmois)
!    deallocate(gsh2o)
!    deallocate(gsmoiseq)
!
!#else
    
    print *, "mmf_start GROUNDWATER VARIABLES: "
    do i = 50,53
        print *, "EQWTD(",i,",35) = ",eqzwt(i,35)
    enddo
    do j = 30,33
        print *, "EQWTD(55,",j,") = ",eqzwt(55,j)
    enddo
    do i = 50,53
        print *, "ISLTYP(",i,",35) = ",isltyp(i,35)
    enddo
    do j = 30,33
        print *, "ISLTYP(55,",j,") = ",isltyp(55,j)
    enddo
    do i = 50,53
        print *, "SMC-1(",i,",1,35) = ",smois(i,1,35)
    enddo
    do j = 30,33
        print *, "SMC-1(55,1,",j,") = ",smois(55,1,j)
    enddo
    do i = 50,53
        print *, "WTD(",i,",35) = ",zwt(i,35)
    enddo
    do j = 30,33
        print *, "WTD(55,",j,") = ",zwt(55,j)
    enddo

    write(LIS_logunit,*) "[INFO] MMF Initialization: Setting NoahmpIO Structure"

    ! -------- initialize NoahmpIO variables

    ! LSM Dimensions and Timesteps
    NoahmpIO%wtddt            = NoahMP50_struc(n)%ts/60.0
    NoahmpIO%nsoil  = NoahMP50_struc(n)%nsoil
    do l=1, Noahmp50_struc(n)%nsoil 
        NoahmpIO%DZS(l) = Noahmp50_struc(n)%sldpth(l)
    enddo

    ! Grid Dimensions
    NoahmpIO%ids    = NOAHMP50_struc(n)%col_min
    NoahmpIO%ide    = NOAHMP50_struc(n)%col_max
    NoahmpIO%jds    = NOAHMP50_struc(n)%row_min
    NoahmpIO%jde    = NOAHMP50_struc(n)%row_max
    NoahmpIO%kds    = 1
    NoahmpIO%kde    = 1
    NoahmpIO%its    = NOAHMP50_struc(n)%col_min
    NoahmpIO%ite    = NOAHMP50_struc(n)%col_max
    NoahmpIO%jts    = NOAHMP50_struc(n)%row_min
    NoahmpIO%jte    = NOAHMP50_struc(n)%row_max
    NoahmpIO%kts    = 1
    NoahmpIO%kte    = 1
    NoahmpIO%ims    = NOAHMP50_struc(n)%col_min
    NoahmpIO%ime    = NOAHMP50_struc(n)%col_max
    NoahmpIO%jms    = NOAHMP50_struc(n)%row_min
    NoahmpIO%jme    = NOAHMP50_struc(n)%row_max
    NoahmpIO%kms    = 1
    NoahmpIO%kme    = 1

    ! Soil and Vegetation
    NoahmpIO%ISLTYP = isltyp
    NoahmpIO%IVGTYP = ivgtyp

    ! MMF Parameters
    !fdepth, topo, riverbed, eqzwt, rivercond, rechclim, pexp , area 
    NoahmpIO%TERRAIN     = topo
    NoahmpIO%AREAXY      = area 
    NoahmpIO%FDEPTHXY    = fdepth
    NoahmpIO%EQZWT       = eqzwt
    NoahmpIO%RECHCLIM    = rechclim
    NoahmpIO%RIVERBEDXY  = riverbed
    NoahmpIO%RIVERCONDXY = rivercond
    NoahmpIO%PEXPXY      = pexp

    ! LSM Quantities 
    !zwt , smois,sh2o, smoiseq, smcwtdxy, deeprechxy, rechxy ,  &
!                            qslatxy, qrfsxy, qspringsxy, 
    NoahmpIO%ZWTXY       = zwt
    NoahmpIO%SMCWTDXY    = smcwtdxy 
    NoahmpIO%SMOIS       = smois
    NoahmpIO%SH2O        = sh2o
    NoahmpIO%SMOISEQ     = smoiseq

    write(LIS_logunit,*) "[INFO] Running MMF Initialization for Noah-MP 5.0"

    call NoahmpGroundwaterInitMain(NoahmpIO)

    ! Assign Outputs back to internal variables
    ! LSM Variables
    zwt                  = NoahmpIO%ZWTXY
    smcwtdxy             = NoahmpIO%SMCWTDXY
    smois                = NoahmpIO%SMOIS
    sh2o                 = NoahmpIO%SH2O
    smoiseq              = NoahmpIO%SMOISEQ

    ! MMF Groundwater Outputs
    deeprechxy           = NoahmpIO%DEEPRECHXY
    rechxy               = NoahmpIO%RECHXY
    qslatxy              = NoahmpIO%QSLATXY
    qrfsxy               = NoahmpIO%QRFSXY
    qspringsxy           = NoahmpIO%QSPRINGSXY
    
    ! Parameters
    rivercond            = NoahmpIO%RIVERCONDXY
    riverbed             = NoahmpIO%RIVERBEDXY
    pexp                 = NoahmpIO%PEXPXY
    eqzwt                = NoahmpIO%EQZWT

!    call  groundwater_init (noahmp50_struc(n)%nsoil,  & !nsoil ,
!                            noahmp50_struc(n)%sldpth, & !dzs, 
!                            isltyp, ivgtyp, wtddt ,    &
!                            fdepth, topo, riverbed, eqzwt, rivercond, pexp , area ,zwt ,  &
!                            smois,sh2o, smoiseq, smcwtdxy, deeprechxy, rechxy ,  &
!                            qslatxy, qrfsxy, qspringsxy,                  &
!                            rechclim  ,                                   &
!                            NOAHMP50_struc(n)%col_min, & !ids,
!                            NOAHMP50_struc(n)%col_max, & !ide, +1 for test
!                            NOAHMP50_struc(n)%row_min, & !jds,
!                            NOAHMP50_struc(n)%row_max, & !jde, 
!                            1, 1,                       & !kds,kde,
!                            NOAHMP50_struc(n)%col_min, & !ims,
!                            NOAHMP50_struc(n)%col_max, & !ime, 
!                            NOAHMP50_struc(n)%row_min, & !jms,
!                            NOAHMP50_struc(n)%row_max, & !jme, 
!                            1, 1,                       & !kms,kme,
!                            NOAHMP50_struc(n)%col_min, & !ips,
!                            NOAHMP50_struc(n)%col_max, & !ipe, 
!                            NOAHMP50_struc(n)%row_min, & !jps,
!                            NOAHMP50_struc(n)%row_max, & !jpe, 
!                            1,1,                        & !kps,kpe,
!                            NOAHMP50_struc(n)%col_min, & !its,
!                            NOAHMP50_struc(n)%col_max, & !ite, 
!                            NOAHMP50_struc(n)%row_min, & !jts,
!                            NOAHMP50_struc(n)%row_max, & !jte, 
!                            1,1)                          !kts,kte
!#endif
    !print*, 'mmf_start GROUNDWATER VARIABLES: '
    !print*, 'SMC-1 = ',smois(18,1,12)
    !print*, 'SMC-2 = ',smois(18,2,12)
    !print*, 'SMC-3 = ',smois(18,3,12)
    !print*, 'SMC-4 = ',smois(18,4,12)
    !print*, 'SMCWTD = ',smcwtdxy(18,12)
    !print*, 'EQWTD = ',eqzwt(18,12)
    !print*, 'WTD = ',zwt(18,12)

    do row=NOAHMP50_struc(n)%row_min, NOAHMP50_struc(n)%row_max
        do col=NOAHMP50_struc(n)%col_min, NOAHMP50_struc(n)%col_max
            t = NOAHMP50_struc(n)%rct_idx(col,row)
            !print*, col
            !print*, row
            !print*, zwt(col,row)
            !print*, t
            ! Added if statement to deal with no-data values. TML
            if(t .ne. LIS_rc%udef) then
                NOAHMP50_struc(n)%noahmp50(t)%zwt       = zwt(col,row) 
                !NOAHMP50_struc(n)%noahmp50(t)%zwt       = zwt(col,row)  !!!! zwt should be the same as wtd 
                NOAHMP50_struc(n)%noahmp50(t)%rivercond = rivercond(col,row) 
                NOAHMP50_struc(n)%noahmp50(t)%smc(:)    = smois(col,:,row) ! smois
                NOAHMP50_struc(n)%noahmp50(t)%sh2o(:)   = sh2o(col,:,row)
                NOAHMP50_struc(n)%noahmp50(t)%smoiseq(:)= smoiseq(col,:,row) 
                if(isltyp(col,row) .eq. 14) then
                    NOAHMP50_struc(n)%noahmp50(t)%smcwtd = 1.0
                else
                    NOAHMP50_struc(n)%noahmp50(t)%smcwtd = smcwtdxy(col,row)
                endif
                NOAHMP50_struc(n)%noahmp50(t)%deeprech  = deeprechxy(col,row)
                NOAHMP50_struc(n)%noahmp50(t)%rech      = rechxy(col,row)
                NOAHMP50_struc(n)%noahmp50(t)%qslat     = qslatxy(col,row) 
                NOAHMP50_struc(n)%noahmp50(t)%qrfs      = qrfsxy(col,row) 
                NOAHMP50_struc(n)%noahmp50(t)%qsprings  = qspringsxy(col,row)
            endif 
            NOAHMP50_struc(n)%rivercond(col, row)    = rivercond(col,row) !!! make a copy to the 2D paramter data structure 
            NOAHMP50_struc(n)%riverbed(col, row)     = riverbed(col,row)  !!! make a copy to the 2D paramter data structure 
            NOAHMP50_struc(n)%eqzwt(col, row)        = eqzwt(col,row)     !!! make a copy 
            NOAHMP50_struc(n)%pexp(col, row)         = pexp(col,row)
        enddo
    enddo 
    deallocate(isltyp)
    deallocate(ivgtyp)
    deallocate(fdepth)
    deallocate(topo)
    deallocate(area)
    deallocate(rechclim)
    deallocate(rivercond)
    deallocate(zwt)
    deallocate(riverbed)
    deallocate(eqzwt)
    deallocate(pexp)
    deallocate(smcwtdxy)
    deallocate(deeprechxy)
    deallocate(rechxy)
    deallocate(qslatxy)
    deallocate(qrfsxy)
    deallocate(qspringsxy)
    deallocate(smois)
    deallocate(sh2o)
    deallocate(smoiseq)
end subroutine mmf_start
