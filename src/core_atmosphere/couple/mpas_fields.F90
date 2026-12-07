module mpas_nuopc_fields
  use mpas_nuopc_utils, only: check, create_esmf_mesh
  use mpas_derived_types, only: domain_type, block_type, mpas_pool_type
  use mpas_kind_types, only: rkind, r8kind, strkind
  use esmf
  use nuopc
  use nuopc_model, only: nuopc_modelget
  use mpas_io, only: MPAS_REAL_FILLVAL
  implicit none

  logical, save :: skip_first_restart_import = .true.

  type cap_field_t
    sequence
    character(len=64)           :: sd_name   = "dummy" ! standard name
    character(len=64)           :: st_name   = "dummy" ! state name
    character(len=64)           :: units     = "-"     ! units
    logical                     :: ad_import = .FALSE. ! advertise import
    logical                     :: ad_export = .FALSE. ! advertise export
    real(ESMF_KIND_R8)          :: vl_fillv  = MPAS_REAL_FILLVAL ! default
    logical                     :: rl_import = .FALSE. ! realize import
    logical                     :: rl_export = .FALSE. ! realize export
  end type cap_field_t

  type memory_flag
     integer :: mem
  end type memory_flag

  ! integer, parameter :: num_field_vars = 20
  ! type(cap_field_t), target, dimension(num_field_vars) :: field_list
  type(cap_field_t), target, dimension(:), allocatable :: field_list
  logical :: initialized = .false.
  logical, parameter :: IMPORT_T = .true.
  logical, parameter :: IMPORT_F = .false.
  logical, parameter :: EXPORT_T = .true.
  logical, parameter :: EXPORT_F = .false.
  logical, parameter :: TMP_EXPORT_T = .false.
  logical, parameter :: TMP_IMPORT_T = .false.
  logical, parameter :: TMP_IMPORT_Q = .true.

  type(ESMF_Mesh) :: mesh_esmf
  logical :: mesh_esmf_initialized = .false.
  logical, parameter :: debug = .false.
  character(len=ESMF_MAXSTR), parameter :: file = __FILE__

  ! Sentinel WRF-Hydro seeds its mesh fields with wherever a cell falls
  ! outside its grid footprint (see field_create_mesh in
  ! WRFHydro_NUOPC_Fields.F90), and that this file also uses for "no valid
  ! data available" on the smois/sh2o import ratio buffers below. -9999.0,
  ! not that file's ESMF_MISSING_VALUE (9.99e20): this file has no
  ! visibility into that WRFHydro-local macro, and -9999.0 survives an
  ! exact round-trip through RKIND (single precision in this build)
  ! unchanged, unlike 9.99e20. CAUTION: this sentinel should never be sent
  ! through a field regridded with ESMF_REGRIDMETHOD_CONSERVE -- the
  ! area-weighted blending at partial source/destination overlaps corrupts
  ! it into near-but-not-exactly-sentinel values that silently poison real
  ! data instead of being screened out. This is exactly what broke the
  ! original infxsrtratio design (replaced by sfcheadrecv above, which
  ! avoids the sentinel by transporting a ratio *input* seeded at the safe,
  ! blendable value 0.0 and having WRF-Hydro compute the ratio locally
  ! instead). The sfcheadrt_buf usage below has this same latent exposure
  ! (an untouched pre-existing pattern, not addressed here).
  real(kind=RKIND), parameter :: coupling_missing_value = -9999.0

contains

  function get_field_list(mpas) result(res)
    type(logical), intent(in), optional :: mpas
    type(cap_field_t), allocatable :: res(:)
    if (.not. initialized) then
       call field_init(mpas)
       initialized = .true.
    end if
    res = field_list
  end function get_field_list

  subroutine add_field_dictionary(fieldList, rc)
    type(cap_field_t), intent(in) :: fieldList(:)
    integer :: rc
    ! local variables
    integer :: n
    logical :: isPresent

    rc = ESMF_SUCCESS
    do n = lbound(fieldList,1), ubound(fieldList,1)
       isPresent = NUOPC_FieldDictionaryHasEntry( &
            fieldList(n)%sd_name, rc=rc)
       if (check(rc, __LINE__, file)) return

       if (.not.isPresent) then
          call NUOPC_FieldDictionaryAddEntry( &
               StandardName=trim(fieldList(n)%sd_name), &
               canonicalUnits=trim(fieldList(n)%units), &
               rc=rc)
          if (check(rc, __LINE__, file)) return
       end if
       ! print *, "field st name: ", trim(fieldList(n)%st_name)
    end do

    if (debug) print *, "FIELD DICTIONARY ADDED"
  end subroutine add_field_dictionary


  subroutine field_init(mpas)
    type(logical), intent(in), optional :: mpas
    field_list = [ &
      !add_field("inst_total_soil_moisture_ratio","smcratio", "-", &
      !  IMPORT_F, EXPORT_F, 1.0d0), &
      !add_field("inst_total_soil_moisture_content","smcret", "m3 m-3", &
      !  IMPORT_F, EXPORT_F, 0.20d0), & 
      !add_field("inst_soil_moisture_content","slc", "m3 m-3", &
      !  IMPORT_F, TMP_EXPORT_T, 0.20d0), &
      !add_field("inst_soil_temperature","stc", "K", &
      !  IMPORT_F, EXPORT_F, 288.d0), &
      ! MPAS -> hydro leg: export-only, carries the current/previous sh2o
      ! ratio (see update_export_fields_after_advance), mirroring the
      ! smcratio1-4 pattern below.
      add_field("soil_liquid_fraction_ratio_layer_1","sh2oratio1", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_liquid_fraction_ratio_layer_2","sh2oratio2", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_liquid_fraction_ratio_layer_3","sh2oratio3", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_liquid_fraction_ratio_layer_4","sh2oratio4", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      ! hydro -> MPAS leg: import-only, carries WRF-Hydro's actual (real,
      ! not ratio) sh2o. Distinct name/standard name from sh2ox1-4 so the
      ! two directions never share a field or its backing memory.
      add_field("liquid_fraction_of_soil_moisture_layer_1_returned","sh2oret1", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("liquid_fraction_of_soil_moisture_layer_2_returned","sh2oret2", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("liquid_fraction_of_soil_moisture_layer_3_returned","sh2oret3", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("liquid_fraction_of_soil_moisture_layer_4_returned","sh2oret4", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      ! MPAS -> hydro leg: export-only, carries the current/previous smois
      ! ratio (see update_export_fields_after_advance).
      add_field("soil_moisture_ratio_layer_1","smcratio1", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_moisture_ratio_layer_2","smcratio2", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_moisture_ratio_layer_3","smcratio3", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      add_field("soil_moisture_ratio_layer_4","smcratio4", "-", &
        IMPORT_F, EXPORT_T, 1.0d0), &
      ! hydro -> MPAS leg: import-only, carries WRF-Hydro's actual (real,
      ! not ratio) soil moisture. Distinct name/standard name from smc1-4
      ! so the two directions never share a field or its backing memory.
      add_field("soil_moisture_fraction_layer_1_returned","smcret1", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("soil_moisture_fraction_layer_2_returned","smcret2", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("soil_moisture_fraction_layer_3_returned","smcret3", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("soil_moisture_fraction_layer_4_returned","smcret4", "m3 m-3", &
        IMPORT_T, EXPORT_F, 0.20d0), &
      add_field("soil_temperature_layer_1","stc1", "K", &
        IMPORT_F, EXPORT_T, 288.d0), &
      add_field("soil_temperature_layer_2","stc2", "K", &
        IMPORT_F, EXPORT_T, 288.d0), &
      add_field("soil_temperature_layer_3","stc3", "K", &
        IMPORT_F, EXPORT_T, 288.d0), &
      add_field("soil_temperature_layer_4","stc4", "K", &
        IMPORT_F, EXPORT_T, 288.d0), &
      add_field("soil_porosity","smcmax1", "1", &
        IMPORT_F, EXPORT_F, 0.45d0), &
      add_field("vegetation_type","vegtyp", "1", &
        IMPORT_F, EXPORT_T, 16.0d0), &
      add_field("surface_water_depth","sfchead", "mm", &
        IMPORT_T, EXPORT_F, 0.00d0), &
      ! MPAS -> hydro leg: export-only, sends back the sfcheadrt_recv
      ! snapshot taken in update_import_fields_before_advance (WRF-Hydro's
      ! own LSM-mean surface head, as received this cycle) so WRF-Hydro can
      ! divide its own infxsrt import by it and compute the infxsrt/sfchead
      ! ratio locally, on its own grid, instead of MPAS computing the ratio
      ! and sending that. Seeded/held at 0.0 rather than a sentinel: 0.0 is
      ! safe to blend through this field's CONSERVE regrid (a destination
      ! cell partly overlapping a dry/no-data source cell just gets a
      ! proportionally diluted value), whereas an extreme sentinel like
      ! coupling_missing_value is not (see WRFHydro_NUOPC_Cap.F90 for the
      ! history of why that broke).
      add_field("surface_water_head_received","sfcheadrecv", "mm", &
        IMPORT_F, EXPORT_T, 0.00d0), &
      add_field("time_step_infiltration_excess","infxsrt", "mm", &
        IMPORT_F, EXPORT_T, 0.00d0), &
      add_field("soil_column_drainage","soldrain", "mm", &
        IMPORT_F, EXPORT_T, 0.00d0) &
      !add_field("surface_runoff_accumulated","sfcrunoff", "mm", &
      !  IMPORT_F, EXPORT_F, 0.00d0), &
      !add_field("subsurface_runoff_accumulated","udrunoff", "mm", &
      !  IMPORT_F, EXPORT_F, 0.00d0) &
        ]

    ! add NoahMP Variables that MPAS provides
    ! if (present(mpas)) then
    !    if (mpas .eqv. .true.) then
    !       field_list = [field_list, &
    !            add_field("surface_runoff_accumulated","sfcrunoff", "mm", &
    !              TMP_IMPORT_Q, EXPORT_T, 0.00d0), &
    !            add_field("subsurface_runoff_accumulated","udrunoff", "mm", &
    !              TMP_IMPORT_Q, EXPORT_F, 0.00d0) &
    !            ]
    !    end if
    ! end if
  end subroutine field_init

  pure function add_field(sd_name, st_name, units, ad_import, ad_export, vl_fillv) result(f)
    character(len=*), intent(in) :: sd_name, st_name, units
    logical, intent(in)         :: ad_import, ad_export
    real(ESMF_KIND_R8), intent(in) :: vl_fillv
    type(cap_field_t) :: f
    f%sd_name   = sd_name
    f%st_name   = st_name
    f%units     = units
    f%ad_import = ad_import
    f%ad_export = ad_export
    f%vl_fillv  = vl_fillv
  end function add_field




!   subroutine advertise_fields_foo(domain)
!     use mpas_atmphys_vars, only: mpas_noahmp
!     use mpas_derived_types, only: domain_type, block_type
!     type(domain_type), pointer, intent(inout) :: domain
!     type(block_type), pointer :: block
!     real, pointer :: var(:)

!     type(ESMF_State)        :: importState, exportStaet

! ! From Noah-MP cap:
! ! Export from land:
! !   call state_setexport_1d(exportState, 'Sl_sfrac', noahmp%model%sncovr1, rc=rc) ! snow cover over land [fraction]
! !   call state_setexport_1d(exportState, 'Fall_lat', noahmp%model%evap, rc=rc) ! ! total latent heat flux [W/m2]
! !   call state_setexport_1d(exportState, 'Fall_sen', noahmp%model%hflx, rc=rc) ! ! sensible heat flux [W/m2]
! !   call state_setexport_1d(exportState, 'Fall_evap', noahmp%model%ep, rc=rc) ! ! potential evaporation [mm/s?]
! !   call state_setexport_1d(exportState, 'Sl_tref', noahmp%model%t2mmp, rc=rc) ! ! combined T2m from tiles
! !   call state_setexport_1d(exportState, 'Sl_qref', noahmp%model%q2mp, rc=rc) ! ! combined q2m from tiles
! !   call state_setexport_1d(exportState, 'Sl_q', noahmp%model%qsurf, rc=rc) ! ! specific humidity at sfc [kg/kg]
! !   call state_setexport_1d(exportState, 'Fall_gflx', noahmp%model%gflux, rc=rc) ! !  soil heat flux [W/m2]
! !   call state_setexport_1d(exportState, 'Fall_roff', noahmp%model%runoff, rc=rc) ! ! surface runoff [mm/s]
! !   call state_setexport_1d(exportState, 'Fall_soff', noahmp%model%drain, rc=rc) ! ! subsurface runoff [mm/s]
! !   call state_setexport_1d(exportState, 'Sl_cmm', noahmp%model%cmm, rc=rc) ! ! ! cm*U [m/s]
! !   call state_setexport_1d(exportState, 'Sl_chh', noahmp%model%chh, rc=rc) ! ! ch*U*rho [kg/m2/s]
! !   call state_setexport_1d(exportState, 'Sl_zvfun', noahmp%model%zvfun, rc=rc) !
! ! Export from land to mediator:
! !   call state_setexport_1d(exportState, 'Sl_lfrin', noahmp%domain%frac, rc=rc)

!     ! Fields in NoahMP
!     ! noahmp%water%flux%RunoffSurface ! subsurface runoff

!     !-------------------------------------------------------------------
!     ! NoahMP Variables
!     ! snowc               ! snow cover fraction []
!     !-------------------------------------------------------------------

!     ! check variables
!     call check_var(mpas_noahmp%snowc, "snowc")
!     ! call check_var(mpas_noahmp%qfx, "qfc latent heat flux")
!     ! call check_var(mpas_noahmp%lh, "lh latent heat flux")
!     ! call check_var(mpas_noahmp%xland, "xland")




!     ! query for exportState
!     ! exportable field: sea_surface_temperature
!     ! call NUOPC_Advertise(exportState, &
!     !      StandardName="sea_surface_temperature", name="sst", rc=rc)
!     ! if (check(rc, __LINE__, file)) return
!     ! ! exportable field: sea_surface_salinity
!     ! call NUOPC_Advertise(exportState, &
!     !      StandardName="sea_surface_salinity", name="sss", rc=rc)
!     ! if (check(rc, __LINE__, file)) return
!     ! ! exportable field: sea_surface_height_above_sea_level
!     ! call NUOPC_Advertise(exportState, &
!     !      StandardName="sea_surface_height_above_sea_level", &
!     !      name="ssh", rc=rc)
!     ! if (check(rc, __LINE__, file)) return

!   end subroutine advertise_fields_foo

  subroutine update_export_fields_after_advance(model, domain, diag_physics)
    use mpas_atmphys_vars, only: mpas_noahmp
    use mpas_pool_routines, only: mpas_pool_get_array, mpas_pool_get_subpool

    type(ESMF_GridComp), intent(inout) :: model
    type(domain_type), intent(in)    :: domain
    type (mpas_pool_type), pointer, intent(inout) :: diag_physics

    type(mpas_pool_type), pointer :: sfc_input
    type(block_type), pointer :: block_l
    real(kind=RKIND), dimension(:), pointer :: soldrain, infxsrt
    real(kind=RKIND), dimension(:,:), pointer :: smois, sh2o, tslb
    integer :: rc, n
    real(kind=RKIND), parameter :: smois_ratio_eps = 1.0d-6

    ! Pack latest MPAS state into NUOPC export buffers.
    ! diag_physics already passed

    block_l => domain % blocklist
    call mpas_pool_get_subpool(block_l%structs, 'sfc_input', sfc_input)

    call mpas_pool_get_array(sfc_input, 'smois', smois) ! stc 1-4
    call mpas_pool_get_array(sfc_input,'tslb'  ,tslb ) ! 1-4
    call mpas_pool_get_array(sfc_input, 'sh2o', sh2o) ! 1-4

    do n=lbound(field_list,1), ubound(field_list,1)
       if (field_list(n)%rl_export .eqv. .false.) then
          cycle
       end if

       select case (trim(field_list(n)%st_name))
       case ("soldrain")
          call mpas_pool_get_array(diag_physics,'soldrain'  ,soldrain )
          mpas_noahmp%soldrain(:) = soldrain(mpas_noahmp%its:mpas_noahmp%ite)
       case("infxsrt")
          call mpas_pool_get_array(diag_physics,'infxsrt'  ,infxsrt )
          mpas_noahmp%infxsrt(:) = infxsrt(mpas_noahmp%its:mpas_noahmp%ite)
          ! sfcheadrecv has no case here: it is farray-bound directly to
          ! mpas_noahmp%sfcheadrt_recv (see field_create_mesh), which is
          ! already refreshed each cycle in
          ! update_import_fields_before_advance's "sfchead" case -- nothing
          ! left to pack at export time.
       case("stc1")
          mpas_noahmp%tslb(:,1) = tslb(1,mpas_noahmp%its:mpas_noahmp%ite)
       case("stc2")
          mpas_noahmp%tslb(:,2) = tslb(2,mpas_noahmp%its:mpas_noahmp%ite)
       case("stc3")
          mpas_noahmp%tslb(:,3) = tslb(3,mpas_noahmp%its:mpas_noahmp%ite)
       case("stc4")
          mpas_noahmp%tslb(:,4) = tslb(4,mpas_noahmp%its:mpas_noahmp%ite)
       case("smcratio1")
          ! Export the ratio of current to previous smois rather than the raw
          ! value. smois1_prev is seeded with the real smois initial condition
          ! in field_create, so this ratio is meaningful from the first call.
          where (mpas_noahmp%smois1_prev(:) > smois_ratio_eps)
             mpas_noahmp%smois1_ratio_buf(:) = smois(1, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%smois1_prev(:)
          elsewhere
             mpas_noahmp%smois1_ratio_buf(:) = 1.0d0
          end where
          print *, "ADCHECK_MPAS: smois1_cur min/max/mean=", &
               minval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               maxval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               sum(smois(1, mpas_noahmp%its:mpas_noahmp%ite))/size(smois(1, mpas_noahmp%its:mpas_noahmp%ite))
          print *, "ADCHECK_MPAS: smois1_cur 1 1000=", &
               smois(1, 1), smois(1, 1000)
          print *, "ADCHECK_MPAS: smois1_prev min/max/mean=", &
               minval(mpas_noahmp%smois1_prev(:)), maxval(mpas_noahmp%smois1_prev(:)), &
               sum(mpas_noahmp%smois1_prev(:))/size(mpas_noahmp%smois1_prev(:))
          print *, "ADCHECK_MPAS: smois1_prev 1 1000=", &
               mpas_noahmp%smois1_prev(1), mpas_noahmp%smois1_prev(1000)
          print *, "ADCHECK_MPAS: smois1_ratio_buf min/max/mean=", &
               minval(mpas_noahmp%smois1_ratio_buf(:)), maxval(mpas_noahmp%smois1_ratio_buf(:)), &
               sum(mpas_noahmp%smois1_ratio_buf(:))/size(mpas_noahmp%smois1_ratio_buf(:))
          print *, "ADCHECK_MPAS: smois1_ratio_buf 1 1000=", &
               mpas_noahmp%smois1_ratio_buf(1), mpas_noahmp%smois1_ratio_buf(1000)
          ! smois1_prev is now snapshotted before MPAS's own physics runs
          ! this cycle (see snapshot_smois_sh2o_before_physics, called from
          ! mpas_atm_nuopc.F90 right before atm_core_run_advance) rather than
          ! carried over from the end of the last export. Updating it here
          ! would make the ratio measure WRF-Hydro's own smcret feedback
          ! instead of MPAS's physics change, creating a runaway feedback
          ! loop between smcratio (MPAS->hydro) and smcret (hydro->MPAS).
          ! Seed the import buffer with the current value so mesh points the
          ! inbound WRF-Hydro regrid does not reach (outside its footprint)
          ! fall back to the unchanged current smois instead of stale data.
          mpas_noahmp%smois1_imp_buf(:) = smois(1, mpas_noahmp%its:mpas_noahmp%ite)
       case("smcratio2")
          where (mpas_noahmp%smois2_prev(:) > smois_ratio_eps)
             mpas_noahmp%smois2_ratio_buf(:) = smois(2, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%smois2_prev(:)
          elsewhere
             mpas_noahmp%smois2_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%smois2_imp_buf(:) = smois(2, mpas_noahmp%its:mpas_noahmp%ite)
       case("smcratio3")
          where (mpas_noahmp%smois3_prev(:) > smois_ratio_eps)
             mpas_noahmp%smois3_ratio_buf(:) = smois(3, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%smois3_prev(:)
          elsewhere
             mpas_noahmp%smois3_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%smois3_imp_buf(:) = smois(3, mpas_noahmp%its:mpas_noahmp%ite)
       case("smcratio4")
          where (mpas_noahmp%smois4_prev(:) > smois_ratio_eps)
             mpas_noahmp%smois4_ratio_buf(:) = smois(4, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%smois4_prev(:)
          elsewhere
             mpas_noahmp%smois4_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%smois4_imp_buf(:) = smois(4, mpas_noahmp%its:mpas_noahmp%ite)
       case("sh2oratio1")
          ! Export the ratio of current to previous sh2o rather than the raw
          ! value, mirroring smcratio1 above. sh2o1_prev is seeded with the
          ! real sh2o initial condition in field_create.
          where (mpas_noahmp%sh2o1_prev(:) > smois_ratio_eps)
             mpas_noahmp%sh2o1_ratio_buf(:) = sh2o(1, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%sh2o1_prev(:)
          elsewhere
             mpas_noahmp%sh2o1_ratio_buf(:) = 1.0d0
          end where
          print *, "ADCHECK_MPAS: sh2o1_cur min/max/mean=", &
               minval(sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               maxval(sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               sum(sh2o(1, mpas_noahmp%its:mpas_noahmp%ite))/size(sh2o(1, mpas_noahmp%its:mpas_noahmp%ite))
          print *, "ADCHECK_MPAS: sh2o1_prev min/max/mean=", &
               minval(mpas_noahmp%sh2o1_prev(:)), maxval(mpas_noahmp%sh2o1_prev(:)), &
               sum(mpas_noahmp%sh2o1_prev(:))/size(mpas_noahmp%sh2o1_prev(:))
          print *, "ADCHECK_MPAS: sh2o1_ratio_buf min/max/mean=", &
               minval(mpas_noahmp%sh2o1_ratio_buf(:)), maxval(mpas_noahmp%sh2o1_ratio_buf(:)), &
               sum(mpas_noahmp%sh2o1_ratio_buf(:))/size(mpas_noahmp%sh2o1_ratio_buf(:))
          ! sh2o1_prev is snapshotted before physics; see comment on smois1_prev above.
          mpas_noahmp%sh2o1_imp_buf(:) = sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)
          print *, "ADCHECK_MPAS: sh2o1_imp_buf min/max/mean=", &
               minval(mpas_noahmp%sh2o1_imp_buf(:)), maxval(mpas_noahmp%sh2o1_imp_buf(:)), &
               sum(mpas_noahmp%sh2o1_imp_buf(:))/size(mpas_noahmp%sh2o1_imp_buf(:))
       case("sh2oratio2")
          where (mpas_noahmp%sh2o2_prev(:) > smois_ratio_eps)
             mpas_noahmp%sh2o2_ratio_buf(:) = sh2o(2, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%sh2o2_prev(:)
          elsewhere
             mpas_noahmp%sh2o2_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%sh2o2_imp_buf(:) = sh2o(2, mpas_noahmp%its:mpas_noahmp%ite)
       case("sh2oratio3")
          where (mpas_noahmp%sh2o3_prev(:) > smois_ratio_eps)
             mpas_noahmp%sh2o3_ratio_buf(:) = sh2o(3, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%sh2o3_prev(:)
          elsewhere
             mpas_noahmp%sh2o3_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%sh2o3_imp_buf(:) = sh2o(3, mpas_noahmp%its:mpas_noahmp%ite)
       case("sh2oratio4")
          where (mpas_noahmp%sh2o4_prev(:) > smois_ratio_eps)
             mpas_noahmp%sh2o4_ratio_buf(:) = sh2o(4, mpas_noahmp%its:mpas_noahmp%ite) / mpas_noahmp%sh2o4_prev(:)
          elsewhere
             mpas_noahmp%sh2o4_ratio_buf(:) = 1.0d0
          end where
          mpas_noahmp%sh2o4_imp_buf(:) = sh2o(4, mpas_noahmp%its:mpas_noahmp%ite)
       end select
    end do
    ! print *, "====="
    ! print *, "tslb shape =", shape(tslb(:,:))
    ! print *, "mpas_noahmp%tslb shape =", shape(mpas_noahmp%tslb(:,:))
    ! print *, "mpas_noahmp%smois shape =", shape(mpas_noahmp%smois(:,:))
    ! print *, "mpas_noahmp%sh2o shape =", shape(mpas_noahmp%sh2o(:,:))
    ! output =>
    ! tslb shape =           4        7936
    ! mpas_noahmp%tslb shape =        7935           4
    ! mpas_noahmp%smois shape =        7935           4
    ! mpas_noahmp%sh2o shape =        7935           4
    ! stop "investigate"

  end subroutine update_export_fields_after_advance

  subroutine snapshot_smois_sh2o_before_physics(domain)
    ! Snapshot smois/sh2o into the *_prev buffers right before MPAS's own
    ! physics (atm_core_run_advance) runs this cycle -- called unconditionally
    ! from mpas_atm_nuopc.F90, after any smcret1-4/sh2oret1-4 import has
    ! already been applied (or, on the very first cycle, skipped) but before
    ! MPAS's physics advances the state.
    !
    ! update_export_fields_after_advance then computes the smcratio/sh2oratio
    ! export as (smois/sh2o after this cycle's physics) / (this snapshot),
    ! which measures only MPAS's own physics-driven change this cycle. This
    ! snapshot must NOT be taken after physics/export (i.e. must not be a
    ! carryover from the previous cycle's post-export state), because the
    ! *_imp_buf fields carrying smcret/sh2oret data back from WRF-Hydro are
    ! imported into smois/sh2o before physics runs -- computing the ratio
    ! against a prior post-export value would then measure WRF-Hydro's own
    ! smc/sh2o change (echoed back via smcret/sh2oret) rather than MPAS's
    ! physics, creating a self-reinforcing feedback loop between smcratio
    ! (MPAS -> hydro) and smcret (hydro -> MPAS) that runs away over time.
    use mpas_atmphys_vars, only: mpas_noahmp
    use mpas_pool_routines, only: mpas_pool_get_array, mpas_pool_get_subpool
    type(domain_type), intent(in) :: domain

    type(mpas_pool_type), pointer :: sfc_input
    type(block_type), pointer :: block_l
    real(kind=RKIND), dimension(:,:), pointer :: smois, sh2o

    block_l => domain % blocklist
    call mpas_pool_get_subpool(block_l%structs, 'sfc_input', sfc_input)
    call mpas_pool_get_array(sfc_input, 'smois', smois)
    call mpas_pool_get_array(sfc_input, 'sh2o', sh2o)

    mpas_noahmp%smois1_prev(:) = smois(1, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%smois2_prev(:) = smois(2, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%smois3_prev(:) = smois(3, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%smois4_prev(:) = smois(4, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%sh2o1_prev(:) = sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%sh2o2_prev(:) = sh2o(2, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%sh2o3_prev(:) = sh2o(3, mpas_noahmp%its:mpas_noahmp%ite)
    mpas_noahmp%sh2o4_prev(:) = sh2o(4, mpas_noahmp%its:mpas_noahmp%ite)
  end subroutine snapshot_smois_sh2o_before_physics

  subroutine update_import_fields_before_advance(model, domain, diag_physics)
    use mpas_atmphys_vars, only: mpas_noahmp
    use mpas_pool_routines, only: mpas_pool_get_array, mpas_pool_get_subpool

    type(ESMF_GridComp), intent(inout) :: model
    type(domain_type), intent(in)    :: domain
    type (mpas_pool_type), pointer, intent(inout) :: diag_physics

    type(mpas_pool_type), pointer :: sfc_input
    type(block_type), pointer :: block_l
    real(kind=RKIND), dimension(:), pointer :: soldrain, infxsrt, sfcheadrt
    real(kind=RKIND), dimension(:,:), pointer :: smois, sh2o, tslb
    integer :: rc, n
    logical :: skip_soil_moisture_import
    ! Sentinel WRF-Hydro seeds its mesh fields with wherever a cell falls
    ! outside its grid footprint (see field_create_mesh in
    ! WRFHydro_NUOPC_Fields.F90). -9999.0, not that file's ESMF_MISSING_VALUE
    ! (9.99e20): this file has no visibility into that WRFHydro-local macro,
    ! and -9999.0 survives an exact round-trip through RKIND (single
    ! precision in this build) unchanged, unlike 9.99e20.
    real(kind=RKIND), parameter :: coupling_missing_value = -9999.0

    block_l => domain % blocklist
    call mpas_pool_get_subpool(block_l%structs, 'sfc_input', sfc_input)

    call mpas_pool_get_array(sfc_input, 'smois', smois) ! stc 1-4
    call mpas_pool_get_array(sfc_input,'tslb'  ,tslb ) ! 1-4
    call mpas_pool_get_array(sfc_input, 'sh2o', sh2o) ! 1-4

    skip_soil_moisture_import = mpas_noahmp%restart_flag .and. skip_first_restart_import
    skip_first_restart_import = .false.

    ! zero out fluxes at the start of the MPAS timestep
    call mpas_pool_get_array(diag_physics,'soldrain'  ,soldrain )
    soldrain(mpas_noahmp%its:mpas_noahmp%ite) = 0.0
    mpas_noahmp%soldrain(mpas_noahmp%its:mpas_noahmp%ite) = 0.0
    call mpas_pool_get_array(diag_physics,'infxsrt'  ,infxsrt )
    infxsrt(mpas_noahmp%its:mpas_noahmp%ite) = 0.0
    mpas_noahmp%infxsrt(mpas_noahmp%its:mpas_noahmp%ite) = 0.0
    call mpas_pool_get_array(diag_physics,'sfcheadrt', sfcheadrt )
    ! noahmp%water%flux%RunoffSurface(:) = 0
    ! noahmp%water%flux%RunoffSubSurface(:) = 0



    do n=lbound(field_list,1), ubound(field_list,1)
       ! print *, field_list(n)%rl_import, ": name = ",trim(field_list(n)%st_name)
       if (field_list(n)%rl_import .eqv. .false.) then
          cycle
       end if

       select case (trim(field_list(n)%st_name))
       case("sfchead")
          ! sfcheadrt_buf carries coupling_missing_value (seeded in
          ! field_create_mesh, WRFHydro_NUOPC_Fields.F90) wherever this MPAS
          ! cell falls outside the WRF-Hydro grid footprint -- only overwrite
          ! sfcheadrt where WRF-Hydro actually returned real data, leaving
          ! MPAS's own value untouched elsewhere (same fix as smcret/sh2oret
          ! below).
          where (mpas_noahmp%sfcheadrt_buf(:) /= coupling_missing_value)
             sfcheadrt(mpas_noahmp%its:mpas_noahmp%ite) = &
                  mpas_noahmp%sfcheadrt_buf(:)
          end where
          ! Snapshot the value actually received this cycle (before zeroing
          ! below), exported back to WRF-Hydro as sfcheadrecv so it can
          ! compute the infxsrt/sfchead ratio locally (see field_init's
          ! sfcheadrecv comment). Store 0.0, not the coupling_missing_value
          ! sentinel, for cells that fell outside WRF-Hydro's footprint --
          ! sfcheadrecv is exported via CONSERVE, and 0.0 is safe to blend
          ! there while the sentinel is not.
          where (mpas_noahmp%sfcheadrt_buf(:) /= coupling_missing_value)
             mpas_noahmp%sfcheadrt_recv(:) = mpas_noahmp%sfcheadrt_buf(:)
          elsewhere
             mpas_noahmp%sfcheadrt_recv(:) = 0.0
          end where
          mpas_noahmp%sfcheadrt_buf(:) = 0.0
       case("stc1")
          tslb(1,mpas_noahmp%its:mpas_noahmp%ite) = &
               mpas_noahmp%tslb(mpas_noahmp%its:mpas_noahmp%ite,1)
       case("stc2")
          tslb(2,mpas_noahmp%its:mpas_noahmp%ite) = &
               mpas_noahmp%tslb(mpas_noahmp%its:mpas_noahmp%ite,2)
       case("stc3")
          tslb(3,mpas_noahmp%its:mpas_noahmp%ite) = &
               mpas_noahmp%tslb(mpas_noahmp%its:mpas_noahmp%ite,3)
       case("stc4")
          tslb(4,mpas_noahmp%its:mpas_noahmp%ite) = &
               mpas_noahmp%tslb(mpas_noahmp%its:mpas_noahmp%ite,4)
       case("smcret1")
          ! smois1_imp_buf carries coupling_missing_value (seeded in
          ! field_create_mesh, WRFHydro_NUOPC_Fields.F90) wherever this MPAS
          ! cell falls outside the WRF-Hydro grid footprint -- only overwrite
          ! smois where WRF-Hydro actually returned real data, leaving MPAS's own
          ! prognostic value untouched elsewhere.
          print *, "ADCHECK_MPAS: smois1 pre-update min/max/mean=", &
               minval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               maxval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               sum(smois(1, mpas_noahmp%its:mpas_noahmp%ite))/size(smois(1, mpas_noahmp%its:mpas_noahmp%ite))
          print *, "ADCHECK_MPAS: smois1 pre-update 1 1000=", &
               smois(1,1), smois(1,1000)
          print *, "ADCHECK_MPAS: smois1_imp_buf valid count=", &
               count(mpas_noahmp%smois1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value), &
               " of ", size(mpas_noahmp%smois1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite))
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%smois1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                smois(1, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%smois1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
          print *, "ADCHECK_MPAS: smois1 post-update (from smcret1) min/max/mean=", &
               minval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               maxval(smois(1, mpas_noahmp%its:mpas_noahmp%ite)), &
               sum(smois(1, mpas_noahmp%its:mpas_noahmp%ite))/size(smois(1, mpas_noahmp%its:mpas_noahmp%ite))
          print *, "ADCHECK_MPAS: smois1 post-update 1 1000=", &
               smois(1,1), smois(1,1000)
       case("smcret2")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%smois2_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                smois(2, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%smois2_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("smcret3")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%smois3_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                smois(3, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%smois3_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("smcret4")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%smois4_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                smois(4, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%smois4_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("sh2oret1")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%sh2o1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                sh2o(1, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%sh2o1_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("sh2oret2")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%sh2o2_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                sh2o(2, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%sh2o2_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("sh2oret3")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%sh2o3_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                sh2o(3, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%sh2o3_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if
       case("sh2oret4")
          if (.not. skip_soil_moisture_import) then
             where (mpas_noahmp%sh2o4_imp_buf(mpas_noahmp%its:mpas_noahmp%ite) /= coupling_missing_value)
                sh2o(4, mpas_noahmp%its:mpas_noahmp%ite) = &
                     mpas_noahmp%sh2o4_imp_buf(mpas_noahmp%its:mpas_noahmp%ite)
             end where
          end if

       end select
    end do

  end subroutine update_import_fields_before_advance


  ! Allocate the data storage for the advertised variables in component’s
  ! ESMF_State (either import or export) so you can read/write values
  subroutine realize_fields(model, domain, fieldList, importState, &
       exportState, realizeAllImport, realizeAllExport, rc)
  ! subroutine realize_fields(fieldList, importState, exportState, grid, &
  ! did, realizeAllImport, realizeAllExport, memr_import, memr_export, rc)
    use mpas_derived_types, only: domain_type
    use mpas_atmphys_vars, only: mpas_noahmp, smois_p

    ! use mpas_atm_dimensions, only: nVertLevels, maxEdges, maxEdges2, num_scalars
    type(ESMF_GridComp), intent(inout) :: model
    type(domain_type), intent(in)    :: domain
    type(cap_field_t), intent(inout) :: fieldList(:)
    type(ESMF_State), intent(inout)   :: importState
    type(ESMF_State), intent(inout)   :: exportState
    integer, intent(out)              :: rc
    ! type(ESMF_Grid), intent(in)       :: grid
    ! integer, intent(in)               :: did
    logical, intent(in)               :: realizeAllImport
    logical, intent(in)               :: realizeAllExport
    ! type(memory_flag)                 :: memr_import
    ! type(memory_flag)                 :: memr_export

    ! local variables
    integer :: n
    logical :: realizeImport
    logical :: realizeExport
    type(ESMF_Field) :: import_field, export_field
    ! type(ESMF_Grid) :: grid


    real(ESMF_KIND_R8), pointer :: fptr(:)
    integer :: numElements, numNodes
    integer, parameter :: did = 0
    ! integer, pointer :: nSoilLevels
    integer :: nSoilLevels
    rc = ESMF_SUCCESS

    print *, "MPAS: entering realize fields"
    if (did /= 0) error stop "Not prepared for parallel yet"

    if (.not. mesh_esmf_initialized) then
       ! create ESMF mesh from MPAS mesh
       mesh_esmf = create_esmf_mesh(domain)
       mesh_esmf_initialized = .true.
    else
       stop "mesh_esmf should be only created once"
    end if

    call ESMF_MeshGet(mesh_esmf, nodeCount=numNodes, &
         elementCount=numElements, rc=rc)
    if (debug) print *, "Mesh element count: ", numElements
    if (debug) print *, "Mesh node count: ", numNodes


    ! ! Create field bundle example
    ! windField = ESMF_FieldCreate(mpas_mesh, typekind=ESMF_TYPEKIND_R8, name='wind', rc=rc)
    ! ! Create FieldBundle and add Fields
    ! call ESMF_FieldBundleCreate(stateBundle, mpas_mesh, rc=rc)
    ! call ESMF_FieldBundleAdd(stateBundle, (/tempField, windField/), rc=rc)


    ! query for importState and exportState
    call NUOPC_ModelGet(model, importState=importState, &
      exportState=exportState, rc=rc)
    if (check(rc, __LINE__, file)) return

    if (debug) then
       call ESMF_StateLog(importState, logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
       call ESMF_StateLog(exportState, logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
    end if

    do n=lbound(fieldList,1), ubound(fieldList,1)
       ! check realize import
      if (fieldList(n)%ad_import) then
        if (realizeAllImport) then
          realizeImport = .true.
        else
          realizeImport = NUOPC_IsConnected(importState, &
               fieldName=trim(fieldList(n)%st_name), rc=rc)
          if (debug) print*, "import field ", trim(fieldList(n)%st_name), &
               " realized", realizeImport
          print*, "import field ", trim(fieldList(n)%st_name), &
               " realized", realizeImport

          if (check(rc, __LINE__, file)) return
        end if
      else
        realizeImport = .false.
      end if

      ! create import field
      if ( realizeImport ) then
         ! print*, "MPAS: importing field ", fieldList(n)%st_name
         ! import_field = field_create(fld_name=fieldList(n)%st_name, &
         !      grid=grid, did=did, memflg=memr_import, rc=rc)
         import_field = field_create(domain, fieldList(n)%st_name, &
             mesh_esmf, did, nSoilLevels, rc=rc)
         if (check(rc, __LINE__, file)) return

         call NUOPC_Realize(importState, field=import_field, rc=rc)
         if (check(rc, __LINE__, file)) return
         call ESMF_LogWrite("MPAS: importing " // fieldList(n)%st_name, ESMF_LOGMSG_INFO, rc=rc)
         if (trim(fieldList(n)%st_name) == "smcret1" .or. &
              trim(fieldList(n)%st_name) == "smcret") then
            mpas_noahmp%smc_import_l = .true.
         else if (trim(fieldList(n)%st_name) == "sh2oret1") then
            mpas_noahmp%sh2o_import_l = .true.
         else if (trim(fieldList(n)%st_name) == "sfchead") then
            mpas_noahmp%sfcheadrt_import_l = .true.
         end if
         fieldList(n)%rl_import = .true.
      else
         call ESMF_StateRemove(importState, (/fieldList(n)%st_name/), &
              relaxedflag=.true., rc=rc)
         if (check(rc, __LINE__, file)) return
         fieldList(n)%rl_import = .false.
      end if


      ! print *, "MPAS: export field ", trim(fieldList(n)%st_name), &
      !      " export ", fieldList(n)%ad_export
      ! --- exports ---
      ! check realize export
      if (fieldList(n)%ad_export) then
         ! print *, "MPAS: export field ", trim(fieldList(n)%st_name), &
         !   " export ", fieldList(n)%ad_export

         if (realizeAllExport) then
            realizeExport = .true.
         else
            realizeExport = NUOPC_IsConnected(exportState, &
                 fieldName = trim(fieldList(n)%st_name),rc=rc)
            if (check(rc, __LINE__, file)) return
         end if
      else
        realizeExport = .false.
      end if


      ! create export field
      if (realizeExport) then
        export_field = field_create(domain, fieldList(n)%st_name, &
             mesh_esmf, did, nSoilLevels, rc=rc)
             ! mesh, did, memr_export, rc=rc)
        if (check(rc, __LINE__, file)) return

        call NUOPC_Realize(exportState, field=export_field, rc=rc)
        if (check(rc, __LINE__, file)) return

        if (trim(fieldList(n)%st_name) == "smcratio1" .or. &
             trim(fieldList(n)%st_name) == "smcratio") then
           mpas_noahmp%smc_export_l = .true.
        end if
        if (trim(fieldList(n)%st_name) == "sh2oratio1") then
           mpas_noahmp%sh2o_export_l = .true.
        end if


        fieldList(n)%rl_export = .true.
        ! print*, "MPAS: realize exporting field ", fieldList(n)%st_name
        call ESMF_LogWrite("MPAS: exporting " // fieldList(n)%st_name, ESMF_LOGMSG_INFO, rc=rc)
      else
         ! print *, "MPAS: realize remove export ", trim(fieldList(n)%st_name),&
         !      " ---------------------------"
        call ESMF_StateRemove(exportState, (/fieldList(n)%st_name/), &
          relaxedflag=.true., rc=rc)
        if (check(rc, __LINE__, file)) return

        fieldList(n)%rl_export = .false.
      end if
    end do

    ! update global field_list
    field_list = fieldList

    print *, "MPAS: exiting realize fields"
  end subroutine realize_fields


  ! Advertise the variables that can be provided or are needed
  subroutine advertise_fields(model,fieldList, importState, exportState, &
       transferOffer, rc)
    use NUOPC_Model, only : NUOPC_ModelGet
    type(ESMF_GridComp), intent(inout) :: model
    type(cap_field_t), intent(in) :: fieldList(:)
    type(ESMF_State), intent(inout) :: importState
    type(ESMF_State), intent(inout) :: exportState
    character(*), intent(in),optional :: transferOffer
    integer, intent(out) :: rc
    ! local variables
    integer :: i, start, end
    ! type(ESMF_GridComp) :: model
    type(ESMF_Clock) :: clock
    type(ESMF_State) :: importState_l
    type(ESMF_State) :: exportState_l

    rc = ESMF_SUCCESS

    call NUOPC_ModelGet(model, importState=importState, &
      exportState=exportState, rc=rc)
    if (check(rc, __LINE__, file)) return

    start = lbound(fieldList,1)
    end = ubound(fieldList,1)

    do i = start, end
      ! if (fieldList(i)%ad_export .or. fieldList(i)%ad_import) then
      !    print *, "Advertising variable: ", trim(fieldList(i)%sd_name)," ", &
      !      trim(fieldList(i)%st_name), " Imp/Exp",  fieldList(i)%ad_import, &
      !      fieldList(i)%ad_export
      ! end if
      if (fieldList(i)%ad_import) then
        call NUOPC_Advertise(importState, &
          StandardName = fieldList(i)%sd_name, &
          Units = fieldList(i)%units, &
          TransferOfferGeomObject = transferOffer, &
          name = fieldList(i)%st_name, &
          rc = rc)
        if (check(rc, __LINE__, file)) return
        if (debug) print *, "MPAS: advertise import ", &
             trim(fieldList(i)%st_name)
      end if

      if (fieldList(i)%ad_export) then
        call NUOPC_Advertise(exportState, &
          StandardName = fieldList(i)%sd_name, &
          Units = fieldList(i)%units, &
          TransferOfferGeomObject = transferOffer, &
          name = fieldList(i)%st_name, &
          rc = rc)
        if (check(rc, __LINE__, file)) return
        ! print *, "MPAS: advertise export ", trim(fieldList(i)%st_name)
        ! print *, "MPAS: advertise export ", trim(fieldList(i)%sd_name), &
        !      trim(fieldList(i)%st_name), &
        !      trim(fieldList(i)%units), &
        !      trim(transferOffer)
      end if
    end do
    print *, "MPAS: Exiting Advertised Fields"
  end subroutine advertise_fields

  subroutine check_var(var, name)
    use machine
    real(kind=kind_noahmp), allocatable, dimension(:), intent(in) :: var
    character(len=*), intent(in) :: name
    if (allocated(var)) then
       print *, "allocated     ", trim(name)
       print *, " : ", var
    else
       print *, "not allocated ", trim(name)
    end if
  end subroutine check_var

  function field_create(domain, fld_name, mesh, did, &
       nSoilLevels, rc) &
       result(field)
    use mpas_kind_types, only: rkind
    use mpas_derived_types, only: domain_type, block_type, mpas_pool_type
    use mpas_atmphys_vars, only: mpas_noahmp, smois_p
    use mpas_pool_routines, only: mpas_pool_get_array, mpas_pool_get_subpool
    ! arguments
    type(domain_type), intent(in) :: domain
    ! type (domain_type), intent(in) :: domain(:)
    character(*), intent(in) :: fld_name
    type(ESMF_Mesh), intent(in) :: mesh
    integer, intent(in) :: did
    integer, intent(in) :: nsoillevels
    ! type(memory_flag), intent(in) :: memflg
    integer,          intent(out) :: rc
    ! return value
    type(ESMF_Field) :: field
    ! local variables
    character(len=16)       :: cmemflg
    real(ESMF_KIND_R8), allocatable, target :: test_array(:,:)
    type(block_type),pointer:: block
    type(mpas_pool_type), pointer :: sfc_input, diag_physics
    real(kind=RKIND),dimension(:,:),pointer:: sh2o,smois,tslb
    real(kind=RKIND),dimension(:),pointer:: sfcheadrt
    real(kind=RKIND), allocatable, target ::  &
         smois_sfc1(:), smois_sfc2(:), smois_sfc3(:), smois_sfc4(:)
    integer :: i, n

    rc = ESMF_SUCCESS
    i = 0
    ! allocate(test_array(4, 40962))
    ! test_array(1,:) = 1
    ! test_array(2,:) = 2
    ! test_array(3,:) = 3
    ! test_array(4,:) = 4
    ! print *, "test_array shape", shape(test_array)

    ! print *, "allocated mpas_noahmp sfcrunoff =", allocated(mpas_noahmp%sfcrunoff)
    ! print *, "shape mpas_noahmp sfcrunoff =", shape(mpas_noahmp%sfcrunoff)


    ! if (memflg .eq. MEMORY_POINTER) then
      select case (trim(fld_name))
      !case ('smcratio') ! soil moisture
      !   ! field = ESMF_FieldCreate(name=fld_name, grid=grid, &
      !   !    farray=domain%smois(:,:,:), gridToFieldMap=(/1,2/), &
      !   !   ungriddedLBound=(/1/), ungriddedUBound=(/nlst(did)%nsoil/), &
      !   !   indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !   print *, "shape mpas_noahmp smois =", shape(mpas_noahmp%smois), "field=", fld_name
      !   field = ESMF_FieldCreate( &
      !        name=fld_name, &
      !        farray=mpas_noahmp%smois(:,:)*0.0+1.0, &
      !        mesh=mesh, &
      !        meshloc=ESMF_MESHLOC_ELEMENT, &
      !        indexflag=ESMF_INDEX_DELOCAL, &
      !        gridToFieldMap=(/1/), &
      !        ungriddedLBound=(/1/), &
      !        ungriddedUBound=(/nSoilLevels/), rc=rc)
      !   ! indexflag=ESMF_INDEX_GLOBAL, &
      !   if (check(rc, __LINE__, file)) return
      !case ('smcret') ! soil moisture
      !   print *, "shape mpas_noahmp smois =", shape(mpas_noahmp%smois), "field=", fld_name
      !   field = ESMF_FieldCreate( &
      !        name=fld_name, &
      !        farray=mpas_noahmp%smois(:,:), &
      !        mesh=mesh, &
      !        meshloc=ESMF_MESHLOC_ELEMENT, &
      !        indexflag=ESMF_INDEX_DELOCAL, &
      !        gridToFieldMap=(/1/), &
      !        ungriddedLBound=(/1/), &
      !        ungriddedUBound=(/nSoilLevels/), rc=rc)
      !   ! indexflag=ESMF_INDEX_GLOBAL, &
      !   if (check(rc, __LINE__, file)) return
      !case ('slc') ! liquid soil moisture
      !   field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
      !        farray=mpas_noahmp%sh2o(:,:), &
      !        gridToFieldMap=(/1/), &
      !        ungriddedLBound=(/1/), &
      !        ungriddedUBound=(/nSoilLevels/), &
      !        meshloc=ESMF_MESHLOC_ELEMENT, &
      !        indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !   if (check(rc, __LINE__, file)) return
      !case ('stc')
      !   field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
      !        farray=mpas_noahmp%tslb(:,:), &
      !        gridToFieldMap=(/1/), &
      !        ungriddedLBound=(/1/), &
      !        ungriddedUBound=(/nSoilLevels/), &
      !        meshloc=ESMF_MESHLOC_ELEMENT, &
      !        indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !   if (check(rc, __LINE__, file)) return
      case ('sh2oratio1')
         ! Export-only: MPAS -> hydro ratio, mirrors smcratio1 below.
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'sh2o', sh2o )
         mpas_noahmp%sh2o1_ratio_buf(:) = sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%sh2o1_prev(:) = sh2o(1, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o1_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oratio2')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'sh2o', sh2o )
         mpas_noahmp%sh2o2_ratio_buf(:) = sh2o(2, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%sh2o2_prev(:) = sh2o(2, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o2_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oratio3')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'sh2o', sh2o )
         mpas_noahmp%sh2o3_ratio_buf(:) = sh2o(3, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%sh2o3_prev(:) = sh2o(3, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o3_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oratio4')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'sh2o', sh2o )
         mpas_noahmp%sh2o4_ratio_buf(:) = sh2o(4, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%sh2o4_prev(:) = sh2o(4, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o4_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oret1')
         ! Import-only: hydro -> MPAS real sh2o. Distinct name and buffer
         ! from sh2oratio1 (export) so the two directions never alias.
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o1_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oret2')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o2_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oret3')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o3_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sh2oret4')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sh2o4_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('smcratio1')
         print *, "shape mpas_noahmp smois =", shape(mpas_noahmp%smois1_ratio_buf), "field=", fld_name
         ! Export-only: MPAS -> hydro ratio.
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'smois', smois )
         mpas_noahmp%smois1_ratio_buf(:) = smois(1, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         ! Seed with the real smois initial condition, not 0, so the very
         ! first ratio computed in update_export_fields_after_advance is
         ! meaningful rather than relying on a first-call special case.
         mpas_noahmp%smois1_prev(:) = smois(1, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois1_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('smcret1')
         print *, "shape mpas_noahmp smois =", shape(mpas_noahmp%smois1_imp_buf), "field=", fld_name
         ! Import-only: hydro -> MPAS real soil moisture. Distinct name and
         ! buffer from smc1 (export/ratio) so the two directions never alias.
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois1_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return





         ! should attach this
         ! in physics_driver
         !  ! type(domain_type),intent(inout):: domain
         ! block => domain % blocklist
         ! do while(associated(block))
         !    if (i > 0) error stop "not sure how to handle this"
         !    call mpas_pool_get_subpool(block%structs,'sfc_input'          ,sfc_input          )
         !    call mpas_pool_get_array(sfc_input,'smois'   ,smois   )
         !    n = size(smois,2)
         !    allocate(smois_sfc1(n))
         !    smois_sfc1(:) = smois(1, 1:n)   ! contiguous copy
         !    ! print *, "shape(smois) =", shape(smois)
         !    i = i + 1
         !    block => block % next
         ! end do

         ! print *, "noahmp", lbound(mpas_noahmp%smois(:,1)), &
         !      ubound(mpas_noahmp%smois(:,1))
         ! print *, "block", lbound(smois_sfc1), ubound(smois_sfc1)
         ! print *, "smois", lbound(smois), ubound(smois)
         ! print *, "its, ite =", mpas_noahmp%its, mpas_noahmp%ite
         ! print *, "should be -1", mpas_noahmp%smois1_buf(1:4)
         ! stop "hi"

         ! get's passed to driver_lsm_noahmp as sfc_input
         ! ----- TRIED THIS AND IT DOESN"T WORK WELL AT ALL
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=mpas_noahmp%smois1_buf(:), &
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         !-----------------
              ! farray=mpas_noahmp%smois_import(:,1), &
              ! farray=mpas_noahmp%smois(:,1), &
              ! farray=smois(1,mpas_noahmp%its:mpas_noahmp%ite), & ! bounds not working we thin

              ! farray=smois(1, mpas_noahmp%its:mpas_noahmp%ite), &
              ! farray=smois_sfc1(mpas_noahmp%its:mpas_noahmp%ite), &
              ! farray=mpas_noahmp%smois_import(mpas_noahmp%its:mpas_noahmp%ite, 1), & ! WORKS
         if (check(rc, __LINE__, file)) return
         ! stop "investigating"
      case ('smcratio2')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'smois', smois )
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=smois(2, mpas_noahmp%its:mpas_noahmp%ite), & ! TESTING
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
         mpas_noahmp%smois2_ratio_buf(:) = smois(2, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%smois2_prev(:) = smois(2, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois2_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('smcret2')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois2_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return

         ! block => domain % blocklist
         ! do while(associated(block))
         !    if (i > 0) error stop "not sure how to handle this"
         !    call mpas_pool_get_subpool(block%structs,'sfc_input'          ,sfc_input          )
         !    call mpas_pool_get_array(sfc_input,'smois'   ,smois   )
         !    n = size(smois,2)
         !    allocate(smois_sfc2(n))
         !    smois_sfc2(:) = smois(2, 1:n)   ! contiguous copy
         !    ! print *, "shape(smois) =", shape(smois)
         !    i = i + 1
         !    block => block % next
         ! end do


         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      ! farray=mpas_noahmp%smois_import(mpas_noahmp%its:mpas_noahmp%ite, 2), &
         !      farray=mpas_noahmp%smois2_buf(:), &
         !      ! farray=mpas_noahmp%smois(:,2), &
         !      ! farray=smois_sfc2(mpas_noahmp%its:mpas_noahmp%ite), &
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
      case ('smcratio3')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'smois', smois )
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=smois(3, mpas_noahmp%its:mpas_noahmp%ite), & ! TESTING
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
         mpas_noahmp%smois3_ratio_buf(:) = smois(3, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%smois3_prev(:) = smois(3, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois3_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('smcret3')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois3_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return

         ! block => domain % blocklist
         ! do while(associated(block))
         !    if (i > 0) error stop "not sure how to handle this"
         !    call mpas_pool_get_subpool(block%structs,'sfc_input'          ,sfc_input          )
         !    call mpas_pool_get_array(sfc_input,'smois'   ,smois   )
         !    n = size(smois,2)
         !    allocate(smois_sfc3(n))
         !    smois_sfc3(:) = smois(3, 1:n)   ! contiguous copy
         !    ! print *, "shape(smois) =", shape(smois)
         !    i = i + 1
         !    block => block % next
         ! end do
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      ! farray=mpas_noahmp%smois_import(:,3), &
         !      ! farray=mpas_noahmp%smois_import(mpas_noahmp%its:mpas_noahmp%ite, 3), &
         !      ! farray=smois(3, mpas_noahmp%its:mpas_noahmp%ite), &
         !      farray=mpas_noahmp%smois3_buf(:), &
         !      ! farray=smois_sfc3(mpas_noahmp%its:mpas_noahmp%ite), &
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
      case ('smcratio4')
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'sfc_input', sfc_input)
         call mpas_pool_get_array(sfc_input,'smois', smois )
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=smois(4, mpas_noahmp%its:mpas_noahmp%ite), & ! TESTING
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
         mpas_noahmp%smois4_ratio_buf(:) = smois(4, mpas_noahmp%its:mpas_noahmp%ite)*0.0+1.0
         mpas_noahmp%smois4_prev(:) = smois(4, mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois4_ratio_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('smcret4')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smois4_imp_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return



         ! block => domain % blocklist
         ! do while(associated(block))
         !    if (i > 0) error stop "not sure how to handle this"
         !    call mpas_pool_get_subpool(block%structs,'sfc_input'          ,sfc_input          )
         !    call mpas_pool_get_array(sfc_input,'smois'   ,smois   )
         !    n = size(smois,2)
         !    allocate(smois_sfc4(n))
         !    smois_sfc4(:) = smois(4, 1:n)   ! contiguous copy
         !    ! print *, "shape(smois) =", shape(smois)
         !    i = i + 1
         !    block => block % next
         ! end do
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      ! farray=mpas_noahmp%smois_import(:,4), &
         !      ! farray=smois(4, mpas_noahmp%its:mpas_noahmp%ite), &
         !      ! farray=mpas_noahmp%smois_import(mpas_noahmp%its:mpas_noahmp%ite, 4), &
         !      ! farray=mpas_noahmp%smois(:,4), &
         !      farray=mpas_noahmp%smois4_buf(:), &
         !      ! farray=smois_sfc4(mpas_noahmp%its:mpas_noahmp%ite), &
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
      case ('smcmax1')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%smcmax_table(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('stc1') ! soil temperature
         ! print *, "tslb shape =", shape(mpas_noahmp%tslb(:,:))
         !  tslb shape =        7935           4
         ! stop "this does NOT  need to be switched to (1,:):"
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%tslb(:,1), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('stc2')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%tslb(:,2), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('stc3')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%tslb(:,3), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('stc4')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%tslb(:,4), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('vegtyp')
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%ivgtyp(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sfchead')
         if (.not. allocated(mpas_noahmp%sfcheadrt_buf)) &
              stop "sfcheadrt_buf not allocated "
         block => domain % blocklist
         call mpas_pool_get_subpool(block%structs,'diag_physics', diag_physics)
         call mpas_pool_get_array(diag_physics,'sfcheadrt', sfcheadrt )
         ! This kinda works? Trying other methoda
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=sfcheadrt(mpas_noahmp%its:mpas_noahmp%ite), & ! TESTING
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         ! if (check(rc, __LINE__, file)) return
         ! print *, "sfc", sfcheadrt

         mpas_noahmp%sfcheadrt_buf(:) = &
              sfcheadrt(mpas_noahmp%its:mpas_noahmp%ite)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sfcheadrt_buf(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('infxsrt')
         ! print *, 'infxsrt =', mpas_noahmp%infxsrt
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%infxsrt, &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('sfcheadrecv')
         ! Export-only: farray-bound directly to sfcheadrt_recv, which
         ! update_import_fields_before_advance's "sfchead" case refreshes
         ! every cycle (already seeded/held at 0.0, never the sentinel --
         ! see that case and NoahmpIOVarInitMod.F90).
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%sfcheadrt_recv(:), &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      case ('soldrain')
         print *, "soldrain allocated: ", allocated(mpas_noahmp%soldrain)
         print *, "soldrain shape: ", shape(mpas_noahmp%soldrain)
         field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
              meshloc=ESMF_MESHLOC_ELEMENT, &
              farray=mpas_noahmp%soldrain, &
              indexflag=ESMF_INDEX_DELOCAL, rc=rc)
         if (check(rc, __LINE__, file)) return
      !case ('sfcrunoff')
      !   stop "implement sfcrunoff in mpas_fields.f90"
         ! print *, "sfcrunoff allocated: ", allocated(mpas_noahmp%sfcrunoff_import)
         ! print *, "sfcrunoff shape: ", shape(mpas_noahmp%sfcrunoff_import)

         ! block => domain % blocklist
         ! do while(associated(block))
         !    if (i > 0) error stop "not sure how to handle this"
         !    call mpas_pool_get_subpool(block%structs,'diag_physics', diag_physics)
         !    call mpas_pool_get_array(diag_physics,'sfcrunoff', sfcrunoff )
         !    n = size(sfcrunoff)
         !    i = i + 1
         !    block => block % next
         ! end do

         ! print *, "sfcrunoff its:ite", mpas_noahmp%its, mpas_noahmp%ite
         ! field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
         !      meshloc=ESMF_MESHLOC_ELEMENT, &
         !      farray=mpas_noahmp%sfcrunoff_import(mpas_noahmp%its:mpas_noahmp%ite), & ! WORKS
         !      ! farray=mpas_noahmp%sfcrunoff_import(mpas_noahmp%its:mpas_noahmp%ite), & ! WORKS
         !      ! farray=sfcrunoff(mpas_noahmp%its:mpas_noahmp%ite), & ! TESTING
         !      indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !   if (check(rc, __LINE__, file)) return
      !case ('udrunoff')
      !   field = ESMF_FieldCreate(name=fld_name, mesh=mesh, &
      !        meshloc=ESMF_MESHLOC_ELEMENT, &
      !        farray=mpas_noahmp%udrunoff(:), &
      !        indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !   if (check(rc, __LINE__, file)) return
      case default
         call ESMF_LogSetError(ESMF_FAILURE, &
              msg="Field hookup missing: "//trim(fld_name), &
              file=file, rcToReturn=rc)
         return  ! bail out
      end select
    ! elseif (memflg .eq. MEMORY_COPY) then
      ! select case (trim(fld_name))
      !   case ('smc','slc','stc')
      !     field = ESMF_FieldCreate(name=fld_name, grid=grid, &
      !       typekind=ESMF_TYPEKIND_FIELD, gridToFieldMap=(/1,2/), &
      !       ungriddedLBound=(/1/), ungriddedUBound=(/nlst(did)%nsoil/), &
      !       indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !     if (check(rc, __LINE__, file)) return
      !   case default
      !     field = ESMF_FieldCreate(name=fld_name, grid=grid, &
      !       typekind=ESMF_TYPEKIND_FIELD, &
      !       indexflag=ESMF_INDEX_DELOCAL, rc=rc)
      !     if (check(rc, __LINE__, file)) return
      ! end select
      ! call ESMF_FieldFill(field, dataFillScheme="const", &
      !   const1=ESMF_MISSING_VALUE, rc=rc)
      ! if (check(rc, __LINE__, file)) return
    ! else
    !   cmemflg = memflg
    !   call ESMF_LogSetError(ESMF_FAILURE, &
    !        msg=": Field memory flag unknown: "//trim(cmemflg), &
    !        file=file, rcToReturn=rc)
    !   return  ! bail out
    ! endif

  end function field_create




end module mpas_nuopc_fields
