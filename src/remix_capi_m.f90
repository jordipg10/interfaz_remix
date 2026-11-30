!> @file remix_capi_m.f90
!> @brief C-interoperable API of REMIX (bind(C) wrappers) for the shared library libremix.dll.
!> @details Exposes the workflow of main_REMIX.f90 as a sequence of C-callable stages acting on an opaque
!>          simulation handle, plus read-only accessors that copy the state of the Fortran objects into
!>          caller-owned plain arrays. Any C-compatible caller (Python ctypes, C, Julia...) can use it:
!>
!>          handle = remix_create(dir_DB, dir_pb, root, mesh_type, is_2D, option_lambdas, option_tpt)
!>          remix_init_transport(handle, write_mixing_ratios)   ! initialise_PDE + mixing ratios + set_transport_trans
!>          remix_read_chemistry(handle)                        ! chemistry%read_chemistry + kinetic time scaling
!>          remix_init_target_waters(handle)                    ! set_target_solids_mesh + set_target_waters (+ Lagrangian indices)
!>          remix_write_u_init(handle)                          ! chemistry%write_u_init (optional)
!>          remix_solve(handle)                                 ! solver dispatch of main_REMIX.f90
!>          remix_write_results(handle)                         ! write_RT
!>          remix_destroy(handle)
!>
!>          Conventions:
!>          - Strings are null-terminated C strings. Output strings are copied into a caller buffer of the given length.
!>          - Array getters copy into a caller buffer of n elements. Called with n = 0 they return the required size
!>            without writing. Otherwise they return REMIX_OK (0) or a negative error code.
!>          - All indices (waters, species, cells, mixing columns) are 1-based, as in the Fortran code.
!>          - The underlying Fortran code still uses error stop on invalid input, which terminates the host process.
!> @author Jordi Petchamé-Guerrero
!> @date November 2025
module remix_capi_m
    use iso_c_binding, only: c_int, c_double, c_char, c_ptr, c_null_ptr, c_null_char, c_loc, c_f_pointer, c_associated
    use RT_m, only: RT_transient_c, RT_1D_transient_c, RT_2D_transient_c
    use PDE_transient_m, only: PDE_transient_c
    use transport_transient_m, only: transport_1D_transient_c, transport_2D_transient_c
    use transport_properties_heterog_m, only: tpt_props_heterog_1D_c
    use spatial_discr_2D_m, only: mesh_2D_Euler_homog_c
    use time_discr_m, only: time_discr_homog_c
    use aqueous_chemistry_m, only: aqueous_chemistry_c
    implicit none
    private

    integer(c_int), parameter :: REMIX_OK = 0_c_int              !< Success
    integer(c_int), parameter :: REMIX_ERR_HANDLE = -1_c_int     !< Null or invalid handle
    integer(c_int), parameter :: REMIX_ERR_STAGE = -2_c_int      !< Call not allowed at the current stage of the workflow
    integer(c_int), parameter :: REMIX_ERR_INDEX = -3_c_int      !< Index out of range
    integer(c_int), parameter :: REMIX_ERR_BUFFER = -4_c_int     !< Caller buffer too small
    integer(c_int), parameter :: REMIX_ERR_UNAVAILABLE = -5_c_int !< Requested data not allocated / not applicable
    integer(c_int), parameter :: REMIX_ERR_ARGUMENT = -6_c_int   !< Invalid argument value

    integer, parameter :: STAGE_CREATED = 0   !< Objects allocated, nothing read yet
    integer, parameter :: STAGE_TRANSPORT = 1 !< Transport initialised (mixing ratios available)
    integer, parameter :: STAGE_CHEM_READ = 2 !< Chemical system and water types read
    integer, parameter :: STAGE_WATERS = 3    !< Target waters and solids initialised (per-cell state available)
    integer, parameter :: STAGE_SOLVED = 4    !< Reactive transport solved

    integer(c_int), parameter :: API_VERSION = 1_c_int !< Incremented on incompatible changes of this interface

    !> Opaque simulation object behind the C handle
    type :: remix_sim_t
        class(RT_transient_c), pointer :: rt => null()   !< Reactive transport object (1D or 2D concrete type)
        class(PDE_transient_c), pointer :: tpt => null() !< Transport object used during initialisation (copied into rt%transport)
        logical :: is_2D = .false.
        integer :: option_tpt = 0
        integer :: option_lambdas = 0
        integer :: mesh_type = 1
        integer :: stage = STAGE_CREATED
        logical :: out_steps_finalized = .false.
        character(len=:), allocatable :: dir_DB
        character(len=:), allocatable :: dir_pb
        character(len=:), allocatable :: root
    end type

    character(len=1024), save :: last_error = ''    !< Message of the last failed call
    logical, save :: runtime_initialised = .false. !< C numeric locale already forced to "C"

    interface
        function c_setlocale(category,locale) bind(C,name='setlocale') result(p)
            import :: c_int, c_ptr, c_char
            integer(c_int), value :: category
            character(kind=c_char), dimension(*) :: locale
            type(c_ptr) :: p
        end function
    end interface

contains

!----------------------------------------------------------------------------------------------------------------------
! Internal helpers
!----------------------------------------------------------------------------------------------------------------------
    !> Same workaround as main_REMIX.f90: a dummy unformatted transfer followed by setlocale(LC_NUMERIC,"C") so that
    !> list-directed reads always use '.' as decimal separator, whatever the host process locale is.
    subroutine init_runtime()
        integer(c_int), parameter :: LC_NUMERIC_WIN = 4_c_int
        type(c_ptr) :: loc_ptr
        integer :: unit_scratch
        if (runtime_initialised) return
        open(newunit=unit_scratch, status='scratch', form='unformatted', access='stream')
        write(unit_scratch) 0_4
        close(unit_scratch)
        loc_ptr = c_setlocale(LC_NUMERIC_WIN, 'C'//c_null_char)
        runtime_initialised = .true.
    end subroutine

    subroutine set_error(msg)
        character(len=*), intent(in) :: msg
        last_error = msg
    end subroutine

    !> Null-terminated C string -> Fortran allocatable string
    function c_to_f_str(cstr) result(fstr)
        character(kind=c_char), intent(in) :: cstr(*)
        character(len=:), allocatable :: fstr
        integer, parameter :: max_len = 32768
        integer :: n, i
        n = 0
        do while (cstr(n+1) /= c_null_char)
            n = n + 1
            if (n >= max_len) exit
        end do
        allocate(character(len=n) :: fstr)
        do i = 1, n
            fstr(i:i) = cstr(i)
        end do
    end function

    !> Fortran string -> null-terminated C buffer of buflen chars (truncation reported as REMIX_ERR_BUFFER)
    function f_to_c_str(fstr, buf, buflen) result(ierr)
        character(len=*), intent(in) :: fstr
        character(kind=c_char), intent(inout) :: buf(*)
        integer, intent(in) :: buflen
        integer(c_int) :: ierr
        integer :: n, i
        n = len_trim(fstr)
        ierr = REMIX_OK
        if (buflen < 1) then
            ierr = REMIX_ERR_BUFFER
            return
        end if
        if (n > buflen-1) then
            n = buflen-1
            ierr = REMIX_ERR_BUFFER
            call set_error('string buffer too small')
        end if
        do i = 1, n
            buf(i) = fstr(i:i)
        end do
        buf(n+1) = c_null_char
    end function

    !> Appends a path separator if the directory does not end with one (the code concatenates dir//root)
    function with_sep(dir) result(out)
        character(len=*), intent(in) :: dir
        character(len=:), allocatable :: out
        integer :: n
        n = len_trim(dir)
        if (n == 0) then
            out = ''
        else if (dir(n:n) == '/' .or. dir(n:n) == '\') then
            out = dir(1:n)
        else
            out = dir(1:n)//'\'
        end if
    end function

    !> Recovers the simulation object from the handle (null on failure, with last_error set)
    function get_sim(handle) result(sim)
        type(c_ptr), value :: handle
        type(remix_sim_t), pointer :: sim
        sim => null()
        if (.not. c_associated(handle)) then
            call set_error('null simulation handle')
            return
        end if
        call c_f_pointer(handle, sim)
    end function

    !> Checks that the simulation has reached at least the required stage
    function check_stage(sim, min_stage) result(ok)
        type(remix_sim_t), pointer :: sim
        integer, intent(in) :: min_stage
        logical :: ok
        ok = sim%stage >= min_stage
        if (.not. ok) then
            select case (min_stage)
            case (STAGE_TRANSPORT)
                call set_error('remix_init_transport must be called first')
            case (STAGE_CHEM_READ)
                call set_error('remix_read_chemistry must be called first')
            case (STAGE_WATERS)
                call set_error('remix_init_target_waters must be called first')
            case (STAGE_SOLVED)
                call set_error('remix_solve must be called first')
            case default
                call set_error('invalid stage')
            end select
        end if
    end function

    !> Transport object and heterogeneous transport properties held by the RT object (1D/2D)
    subroutine get_transport(sim, tpt, props)
        type(remix_sim_t), pointer :: sim
        class(PDE_transient_c), pointer :: tpt
        class(tpt_props_heterog_1D_c), pointer :: props
        tpt => null()
        props => null()
        select type (rt => sim%rt)
        type is (RT_1D_transient_c)
            tpt => rt%transport
            props => rt%transport%tpt_props_heterog
        type is (RT_2D_transient_c)
            tpt => rt%transport
            props => rt%transport%tpt_props_heterog
        end select
    end subroutine

    !> Water i of the chemistry object (waters array), null with error if out of range
    function get_water(sim, i) result(w)
        type(remix_sim_t), pointer :: sim
        integer, intent(in) :: i
        type(aqueous_chemistry_c), pointer :: w
        w => null()
        if (.not. allocated(sim%rt%chemistry%waters)) then
            call set_error('waters not allocated')
            return
        end if
        if (i < 1 .or. i > size(sim%rt%chemistry%waters)) then
            call set_error('water index out of range')
            return
        end if
        w => sim%rt%chemistry%waters(i)
    end function

    !> Copies the aqueous species values of a water (array indexed as its concentrations) in aqueous phase order
    function copy_aq_species_array(w, arr, buf, n) result(ierr)
        type(aqueous_chemistry_c), intent(in) :: w
        real(kind=8), intent(in) :: arr(:)
        real(c_double), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        integer :: nsp, j
        if (.not. allocated(w%indices_aq_species) .or. .not. associated(w%aq_phase)) then
            call set_error('water species indices not set')
            ierr = REMIX_ERR_UNAVAILABLE
            return
        end if
        nsp = w%aq_phase%num_species
        if (n == 0) then
            ierr = int(nsp, c_int)
            return
        end if
        if (n < nsp) then
            call set_error('buffer too small')
            ierr = REMIX_ERR_BUFFER
            return
        end if
        do j = 1, nsp
            buf(j) = arr(w%indices_aq_species(j))
        end do
        ierr = REMIX_OK
    end function

    !> Copies a plain real array honouring the n = 0 size-query convention
    function copy_real_array(arr, buf, n) result(ierr)
        real(kind=8), intent(in) :: arr(:)
        real(c_double), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        if (n == 0) then
            ierr = int(size(arr), c_int)
            return
        end if
        if (n < size(arr)) then
            call set_error('buffer too small')
            ierr = REMIX_ERR_BUFFER
            return
        end if
        buf(1:size(arr)) = arr
        ierr = REMIX_OK
    end function

    !> Copies a rank-2 real array in Fortran column-major order honouring the n = 0 size-query convention
    function copy_real_matrix(mat, buf, n) result(ierr)
        real(kind=8), intent(in) :: mat(:,:)
        real(c_double), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        integer :: i, j, k
        if (n == 0) then
            ierr = int(size(mat), c_int)
            return
        end if
        if (n < size(mat)) then
            call set_error('buffer too small')
            ierr = REMIX_ERR_BUFFER
            return
        end if
        k = 0
        do j = 1, size(mat, 2)
            do i = 1, size(mat, 1)
                k = k + 1
                buf(k) = mat(i, j)
            end do
        end do
        ierr = REMIX_OK
    end function

    !> Copies a plain integer array honouring the n = 0 size-query convention
    function copy_int_array(arr, buf, n) result(ierr)
        integer(kind=4), intent(in) :: arr(:)
        integer(c_int), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        if (n == 0) then
            ierr = int(size(arr), c_int)
            return
        end if
        if (n < size(arr)) then
            call set_error('buffer too small')
            ierr = REMIX_ERR_BUFFER
            return
        end if
        buf(1:size(arr)) = int(arr, c_int)
        ierr = REMIX_OK
    end function

!----------------------------------------------------------------------------------------------------------------------
! Library information and error reporting
!----------------------------------------------------------------------------------------------------------------------
    function remix_api_version() bind(C, name='remix_api_version') result(v)
        integer(c_int) :: v
        v = API_VERSION
    end function

    function remix_get_last_error(buf, buflen) bind(C, name='remix_get_last_error') result(ierr)
        character(kind=c_char), intent(inout) :: buf(*)
        integer(c_int), value :: buflen
        integer(c_int) :: ierr
        ierr = f_to_c_str(last_error, buf, int(buflen))
    end function

!----------------------------------------------------------------------------------------------------------------------
! Lifecycle and workflow stages (mirror main_REMIX.f90)
!----------------------------------------------------------------------------------------------------------------------
    !> Allocates the RT and transport objects of the right dimensionality and stores the problem configuration.
    !> Returns a null handle on invalid arguments (see remix_get_last_error).
    function remix_create(dir_DB, dir_pb, root, mesh_type, is_2D, option_lambdas, option_tpt) &
        bind(C, name='remix_create') result(handle)
        character(kind=c_char), intent(in) :: dir_DB(*)
        character(kind=c_char), intent(in) :: dir_pb(*)
        character(kind=c_char), intent(in) :: root(*)
        integer(c_int), value :: mesh_type
        integer(c_int), value :: is_2D
        integer(c_int), value :: option_lambdas
        integer(c_int), value :: option_tpt
        type(c_ptr) :: handle
        type(remix_sim_t), pointer :: sim
        handle = c_null_ptr
        call init_runtime()
        if (option_tpt /= 0 .and. option_tpt /= 1) then
            call set_error('option_tpt must be 0 (Eulerian) or 1 (Lagrangian)')
            return
        end if
        if (option_lambdas /= 0 .and. option_lambdas /= 1) then
            call set_error('option_lambdas must be 0 (compute) or 1 (read from file)')
            return
        end if
        allocate(sim)
        sim%dir_DB = with_sep(c_to_f_str(dir_DB))
        sim%dir_pb = with_sep(c_to_f_str(dir_pb))
        sim%root = trim(c_to_f_str(root))
        sim%mesh_type = int(mesh_type)
        sim%is_2D = (is_2D /= 0)
        sim%option_lambdas = int(option_lambdas)
        sim%option_tpt = int(option_tpt)
        if (sim%is_2D) then
            allocate(RT_2D_transient_c :: sim%rt)
            allocate(transport_2D_transient_c :: sim%tpt)
        else
            allocate(RT_1D_transient_c :: sim%rt)
            allocate(transport_1D_transient_c :: sim%tpt)
        end if
        call sim%tpt%set_Lagr_flag(sim%option_tpt == 1)
        sim%stage = STAGE_CREATED
        handle = c_loc(sim)
    end function

    !> Frees the simulation object. The handle must not be used afterwards.
    function remix_destroy(handle) bind(C, name='remix_destroy') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (associated(sim%rt)) deallocate(sim%rt)
        if (associated(sim%tpt)) deallocate(sim%tpt)
        deallocate(sim)
        ierr = REMIX_OK
    end function

    !> Transport initialisation section of main_REMIX.f90. With option_lambdas = 0 the mixing ratios are computed
    !> from the transport matrices (and written to files if write_mixing_ratios /= 0), with option_lambdas = 1 the
    !> WMA time discretisation and the mixing ratios are read from files (1D only, stationary flux) after the
    !> usual initialise_PDE (mesh, BCs, transport properties).
    function remix_init_transport(handle, write_mixing_ratios) bind(C, name='remix_init_transport') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: write_mixing_ratios
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        type(time_discr_homog_c) :: time_discr_WMA
        integer(kind=4) :: int_method_chem
        character(len=8) :: tpt_tag
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (sim%stage /= STAGE_CREATED) then
            call set_error('transport already initialised')
            ierr = REMIX_ERR_STAGE
            return
        end if
        if (sim%option_lambdas == 0) then
            call sim%tpt%initialise_PDE(sim%dir_pb, sim%root, sim%mesh_type)
            call sim%tpt%allocate_arrays_PDE()
            select type (tpt => sim%tpt)
            type is (transport_1D_transient_c)
                call tpt%allocate_conc_init()
            end select
            call sim%tpt%compute_mixing_ratios_Delta_t_homog()
            if (write_mixing_ratios /= 0) then
                if (sim%tpt%Lagr_flag) then
                    tpt_tag = '_Lagr'
                else
                    tpt_tag = '_Euler'
                end if
                if (sim%tpt%spatial_discr%Num_targets > 200) then
                    call sim%tpt%write_mixing_ratios_conc_bin(sim%dir_pb//sim%root//trim(tpt_tag)//'_mixing_ratios_conc.bin')
                    call sim%tpt%write_mixing_ratios_R_bin(sim%dir_pb//sim%root//trim(tpt_tag)//'_mixing_ratios_R.bin')
                else
                    call sim%tpt%write_mixing_ratios_conc_rows(sim%dir_pb//sim%root//trim(tpt_tag)//'_mixing_ratios_conc.out')
                    call sim%tpt%write_mixing_ratios_R_rows(sim%dir_pb//sim%root//trim(tpt_tag)//'_mixing_ratios_R.out')
                end if
            end if
            call sim%rt%set_transport_trans(sim%tpt)
        else
            select type (tpt => sim%tpt)
            type is (transport_1D_transient_c)
                call tpt%initialise_PDE(sim%dir_pb, sim%root, sim%mesh_type)
                call time_discr_WMA%read_time_discr_WMA(sim%dir_pb, sim%root, int_method_chem)
                if (.not. tpt%tpt_props_heterog%stat_flag) then
                    call set_error('option_lambdas = 1 requires a stationary flux (transient flag .false. in _tpt_props.dat)')
                    ierr = REMIX_ERR_ARGUMENT
                    return
                end if
                call tpt%set_time_discr(time_discr_WMA)
                call tpt%read_transport_data_WMA(sim%dir_pb, sim%root)
            class default
                call set_error('option_lambdas = 1 (read mixing ratios from file) is only implemented for 1D problems')
                ierr = REMIX_ERR_ARGUMENT
                return
            end select
            call sim%rt%set_transport_trans(sim%tpt)
        end if
        sim%stage = STAGE_TRANSPORT
        ierr = REMIX_OK
    end function

    !> chemistry%read_chemistry followed by the kinetic mineral time-scaling configuration of main_REMIX.f90
    function remix_read_chemistry(handle) bind(C, name='remix_read_chemistry') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        integer :: i_min
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (sim%stage /= STAGE_TRANSPORT) then
            if (sim%stage < STAGE_TRANSPORT) then
                call set_error('remix_init_transport must be called first')
            else
                call set_error('chemistry already read')
            end if
            ierr = REMIX_ERR_STAGE
            return
        end if
        call sim%rt%chemistry%read_chemistry(sim%root, sim%dir_pb, sim%dir_DB)
        do i_min = 1, sim%rt%chemistry%chem_syst%num_minerals_kin
            call sim%rt%chemistry%chem_syst%min_kin_reacts(i_min)%set_time_scaling(sim%rt%chemistry%time_scaling_flag)
        end do
        sim%stage = STAGE_CHEM_READ
        ierr = REMIX_OK
    end function

    !> Chemistry initialisation section of main_REMIX.f90: target solids on the mesh, target waters, and the
    !> upstream/downstream water indices of the Lagrangian scheme (plus 2D index remapping and solid times).
    function remix_init_target_waters(handle) bind(C, name='remix_init_target_waters') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        real(kind=8), allocatable :: vy_zero(:)
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (sim%stage /= STAGE_CHEM_READ) then
            if (sim%stage < STAGE_CHEM_READ) then
                call set_error('remix_read_chemistry must be called first')
            else
                call set_error('target waters already initialised')
            end if
            ierr = REMIX_ERR_STAGE
            return
        end if
        select type (rt => sim%rt)
        type is (RT_1D_transient_c)
            call rt%chemistry%set_target_solids_mesh(rt%transport%spatial_discr)
            call rt%set_target_waters(rt%transport%spatial_discr, rt%transport%Lagr_flag, rt%transport%BCs%labels, &
                rt%transport%tpt_props_heterog%porosity, sim%dir_pb, sim%root)
            if (rt%transport%Lagr_flag) then
                allocate(vy_zero(rt%chemistry%num_target_waters))
                vy_zero = 0d0
                call rt%chemistry%set_downstream_water_indices(rt%transport%mix_conc_indices, &
                    rt%chemistry%num_target_waters, rt%transport%tpt_props_heterog%flux_cent, vy_zero)
                call rt%chemistry%set_upstream_water_indices(rt%transport%mix_conc_indices, &
                    rt%chemistry%num_target_waters, rt%transport%tpt_props_heterog%flux_cent, vy_zero)
                deallocate(vy_zero)
            end if
        type is (RT_2D_transient_c)
            call rt%chemistry%set_target_solids_mesh(rt%transport%spatial_discr)
            call rt%set_target_waters(rt%transport%spatial_discr, rt%transport%Lagr_flag, rt%transport%BCs%labels, &
                rt%transport%tpt_props_heterog%porosity, sim%dir_pb, sim%root)
            call rt%remap_mix_indices()
            if (rt%transport%Lagr_flag) then
                select type (mesh => rt%transport%spatial_discr)
                type is (mesh_2D_Euler_homog_c)
                    call rt%chemistry%set_downstream_water_indices(rt%transport%mix_conc_indices, &
                        mesh%Num_cells_x, rt%transport%tpt_props_heterog%flux_cent, rt%transport%tpt_props_heterog%flux_cent_y)
                    call rt%chemistry%set_upstream_water_indices(rt%transport%mix_conc_indices, &
                        mesh%Num_cells_x, rt%transport%tpt_props_heterog%flux_cent, rt%transport%tpt_props_heterog%flux_cent_y)
                class default
                    call set_error('unsupported 2D mesh type for downstream water indices')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end select
                call rt%set_target_solids_time()
            end if
        end select
        sim%stage = STAGE_WATERS
        ierr = REMIX_OK
    end function

    !> chemistry%write_u_init: initial aqueous components and species grouped by reactive zone (root_u_init.out)
    function remix_write_u_init(handle) bind(C, name='remix_write_u_init') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_WATERS)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        call sim%rt%chemistry%write_u_init(sim%dir_pb, sim%root//'_u_init.out')
        ierr = REMIX_OK
    end function

    !> Solver dispatch of main_REMIX.f90 (stationary/transient flux, Lagrangian/Eulerian, ideal/non-ideal,
    !> lumped/consistent). The output time steps are finalised before the first solve.
    function remix_solve(handle) bind(C, name='remix_solve') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        logical :: stat_flag, Lagr_flag, lump_flag
        integer :: act_model
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_WATERS)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        select type (rt => sim%rt)
        type is (RT_1D_transient_c)
            stat_flag = rt%transport%tpt_props_heterog%stat_flag
            Lagr_flag = rt%transport%Lagr_flag
            if (.not. sim%out_steps_finalized) call rt%chemistry%chem_out_options%finalize_time_steps(rt%transport%time_discr%Num_time)
        type is (RT_2D_transient_c)
            stat_flag = rt%transport%tpt_props_heterog%stat_flag
            Lagr_flag = rt%transport%Lagr_flag
            if (.not. sim%out_steps_finalized) call rt%chemistry%chem_out_options%finalize_time_steps(rt%transport%time_discr%Num_time)
        end select
        sim%out_steps_finalized = .true.
        act_model = sim%rt%chemistry%act_coeffs_model
        lump_flag = sim%rt%chemistry%lump_flag
        if (stat_flag) then
            if (Lagr_flag) then
                if (act_model == 0 .and. lump_flag) then
                    call sim%rt%solve_RT_ideal_lump_Lagr_stat_flux(sim%dir_pb, sim%root)
                else if (act_model == 0 .and. .not. lump_flag) then
                    call sim%rt%solve_RT_ideal_cons_Lagr_stat_flux(sim%dir_pb, sim%root)
                else if (act_model > 0 .and. lump_flag) then
                    call sim%rt%solve_RT_lump_Lagr_stat_flux(sim%dir_pb, sim%root)
                else
                    call sim%rt%solve_RT_cons_Lagr_stat_flux(sim%dir_pb, sim%root)
                end if
            else
                select type (rt => sim%rt)
                type is (RT_1D_transient_c)
                    call rt%chemistry%solve_reactive_mixing(sim%dir_pb, sim%root, rt%transport%mixing_ratios_conc, &
                        rt%transport%mixing_ratios_R, rt%transport%mix_conc_indices, rt%transport%time_discr, &
                        rt%transport%time_discr%theta_r)
                type is (RT_2D_transient_c)
                    call rt%chemistry%solve_reactive_mixing(sim%dir_pb, sim%root, rt%transport%mixing_ratios_conc, &
                        rt%transport%mixing_ratios_R, rt%transport%mix_conc_indices, rt%transport%time_discr, &
                        rt%transport%time_discr%theta_r)
                end select
            end if
        else
            if (act_model == 0 .and. lump_flag) then
                if (Lagr_flag) then
                    call sim%rt%solve_RT_ideal_lump_Lagr_trans_flux(sim%dir_pb, sim%root)
                else
                    call sim%rt%solve_RT_ideal_lump_Euler_trans_flux(sim%dir_pb, sim%root)
                end if
            else
                call set_error('RT solver not implemented for transient flux with non-ideal or consistent mixing')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
        end if
        sim%stage = STAGE_SOLVED
        ierr = REMIX_OK
    end function

    !> write_RT: results files of the reactive transport simulation in the problem directory
    function remix_write_results(handle) bind(C, name='remix_write_results') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_WATERS)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        call sim%rt%write_RT(sim%dir_pb, sim%root)
        ierr = REMIX_OK
    end function

!----------------------------------------------------------------------------------------------------------------------
! Scalar accessors
!----------------------------------------------------------------------------------------------------------------------
    function remix_get_stage(handle) bind(C, name='remix_get_stage') result(v)
        type(c_ptr), value :: handle
        integer(c_int) :: v
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            v = REMIX_ERR_HANDLE
            return
        end if
        v = int(sim%stage, c_int)
    end function

    !> Integer properties by key (single entry point keeps the C surface small):
    !>  1 num_waters, 2 num_target_waters, 3 num_wat_types, 4 num_aq_species, 5 num_aq_prim_species,
    !>  6 num_minerals, 7 num_eq_reacts, 8 num_kin_reacts, 9 num_reactive_zones, 10 num_cells, 11 dim,
    !> 12 num_time_steps, 13 lump_flag, 14 act_coeffs_model, 15 stat_flag, 16 Lagr_flag, 17 int_method_chem,
    !> 18 num_mixing_cols, 19 is_2D, 20 num_minerals_kin, 21 num_minerals_eq, 22 num_target_solids, 23 mesh_type
    function remix_get_int(handle, key, value) bind(C, name='remix_get_int') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: key
        integer(c_int), intent(out) :: value
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        class(PDE_transient_c), pointer :: tpt
        class(tpt_props_heterog_1D_c), pointer :: props
        value = 0
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        ierr = REMIX_OK
        select case (key)
        case (11)
            if (sim%is_2D) then
                value = 2
            else
                value = 1
            end if
        case (19)
            value = merge(1_c_int, 0_c_int, sim%is_2D)
        case (16)
            value = merge(1_c_int, 0_c_int, sim%option_tpt == 1)
        case (23)
            value = int(sim%mesh_type, c_int)
        case (10, 12, 15, 17, 18)
            if (.not. check_stage(sim, STAGE_TRANSPORT)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            call get_transport(sim, tpt, props)
            select case (key)
            case (10)
                value = int(tpt%spatial_discr%Num_targets, c_int)
            case (12)
                value = int(tpt%time_discr%Num_time, c_int)
            case (15)
                value = merge(1_c_int, 0_c_int, props%stat_flag)
            case (17)
                value = int(tpt%time_discr%int_method_chem, c_int)
            case (18)
                value = int(tpt%mixing_ratios_conc%num_cols, c_int)
            end select
        case (3, 4, 5, 6, 7, 8, 9, 13, 14, 20, 21)
            if (.not. check_stage(sim, STAGE_CHEM_READ)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            associate (chem => sim%rt%chemistry)
            select case (key)
            case (3)
                value = int(chem%num_wat_types, c_int)
            case (4)
                value = int(chem%chem_syst%aq_phase%num_species, c_int)
            case (5)
                value = int(chem%chem_syst%speciation_alg%num_aq_prim_species, c_int)
            case (6)
                value = int(chem%chem_syst%num_minerals, c_int)
            case (7)
                value = int(chem%chem_syst%speciation_alg%num_eq_reactions, c_int)
            case (8)
                value = int(chem%chem_syst%num_kin_reacts, c_int)
            case (9)
                value = int(chem%num_reactive_zones, c_int)
            case (13)
                value = merge(1_c_int, 0_c_int, chem%lump_flag)
            case (14)
                value = int(chem%act_coeffs_model, c_int)
            case (20)
                value = int(chem%chem_syst%num_minerals_kin, c_int)
            case (21)
                value = int(chem%chem_syst%num_minerals_eq, c_int)
            end select
            end associate
        case (1, 2, 22)
            if (.not. check_stage(sim, STAGE_WATERS)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            select case (key)
            case (1)
                value = int(sim%rt%chemistry%num_waters, c_int)
            case (2)
                value = int(sim%rt%chemistry%num_target_waters, c_int)
            case (22)
                value = int(sim%rt%chemistry%num_target_solids, c_int)
            end select
        case default
            call set_error('unknown integer property key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    end function

    !> Real properties by key: 1 Final_time, 2 theta_r, 3 theta_t, 4 Delta_t of step k (k = index argument),
    !> 5 domain measure (length/area), 6 cross_area
    function remix_get_real(handle, key, index, value) bind(C, name='remix_get_real') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: key
        integer(c_int), value :: index
        real(c_double), intent(out) :: value
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        class(PDE_transient_c), pointer :: tpt
        class(tpt_props_heterog_1D_c), pointer :: props
        value = 0d0
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_TRANSPORT)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        call get_transport(sim, tpt, props)
        ierr = REMIX_OK
        select case (key)
        case (1)
            value = tpt%time_discr%Final_time
        case (2)
            value = tpt%time_discr%theta_r
        case (3)
            value = tpt%time_discr%theta_t
        case (4)
            if (index < 1 .or. index > tpt%time_discr%Num_time) then
                call set_error('time step index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            value = tpt%time_discr%get_Delta_t(int(index))
        case (5)
            value = tpt%spatial_discr%measure
        case (6)
            value = tpt%spatial_discr%cross_area
        case default
            call set_error('unknown real property key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    end function

    !> Per-water scalar by key: 1 pH, 2 pe, 3 ionic strength, 4 salinity, 5 alkalinity, 6 temperature [K],
    !> 7 density, 8 volume, 9 x coordinate of its target solid (if linked), 10 y coordinate
    function remix_get_water_real(handle, i_water, key, value) bind(C, name='remix_get_water_real') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: i_water
        integer(c_int), value :: key
        real(c_double), intent(out) :: value
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        type(aqueous_chemistry_c), pointer :: w
        value = 0d0
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_WATERS)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        w => get_water(sim, int(i_water))
        if (.not. associated(w)) then
            ierr = REMIX_ERR_INDEX
            return
        end if
        ierr = REMIX_OK
        select case (key)
        case (1)
            value = w%pH
        case (2)
            value = w%pe
        case (3)
            value = w%ionic_strength
        case (4)
            value = w%salinity
        case (5)
            value = w%alkalinity
        case (6)
            value = w%temp
        case (7)
            value = w%density
        case (8)
            value = w%volume
        case (9, 10)
            if (.not. associated(w%solid_chemistry)) then
                call set_error('water has no solid chemistry')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (.not. associated(w%solid_chemistry%tar)) then
                call set_error('target solid not linked to a mesh target')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (key-8 > size(w%solid_chemistry%tar%coord)) then
                call set_error('coordinate not available in this dimension')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            value = w%solid_chemistry%tar%coord(key-8)
        case default
            call set_error('unknown water property key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    end function

!----------------------------------------------------------------------------------------------------------------------
! Name accessors
!----------------------------------------------------------------------------------------------------------------------
    !> Names by kind: 1 aqueous species i (aqueous phase order), 2 mineral i (chem_syst%minerals order),
    !> 3 equilibrium reaction i, 4 kinetic reaction i, 5 water type i, 6 water i
    function remix_get_name(handle, kind, i, buf, buflen) bind(C, name='remix_get_name') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: kind
        integer(c_int), value :: i
        character(kind=c_char), intent(inout) :: buf(*)
        integer(c_int), value :: buflen
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_CHEM_READ)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        associate (chem => sim%rt%chemistry)
        select case (kind)
        case (1)
            if (i < 1 .or. i > chem%chem_syst%aq_phase%num_species) then
                call set_error('aqueous species index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            ierr = f_to_c_str(chem%chem_syst%aq_phase%aq_species(i)%name, buf, int(buflen))
        case (2)
            if (i < 1 .or. i > chem%chem_syst%num_minerals) then
                call set_error('mineral index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            ierr = f_to_c_str(chem%chem_syst%minerals(i)%mineral%name, buf, int(buflen))
        case (3)
            if (.not. allocated(chem%chem_syst%eq_reacts)) then
                call set_error('equilibrium reactions not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (i < 1 .or. i > size(chem%chem_syst%eq_reacts)) then
                call set_error('equilibrium reaction index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            ierr = f_to_c_str(chem%chem_syst%eq_reacts(i)%name, buf, int(buflen))
        case (4)
            if (i < 1 .or. i > chem%chem_syst%num_kin_reacts) then
                call set_error('kinetic reaction index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            if (.not. associated(chem%chem_syst%kin_reacts(i)%kin_reaction)) then
                call set_error('kinetic reaction not associated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = f_to_c_str(chem%chem_syst%kin_reacts(i)%kin_reaction%name, buf, int(buflen))
        case (5)
            if (i < 1 .or. i > chem%num_wat_types) then
                call set_error('water type index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            ierr = f_to_c_str(chem%wat_types(i)%name, buf, int(buflen))
        case (6)
            if (.not. check_stage(sim, STAGE_WATERS)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            if (.not. allocated(chem%waters) .or. i < 1 .or. i > size(chem%waters)) then
                call set_error('water index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            ierr = f_to_c_str(chem%waters(i)%name, buf, int(buflen))
        case default
            call set_error('unknown name kind')
            ierr = REMIX_ERR_ARGUMENT
        end select
        end associate
    end function

!----------------------------------------------------------------------------------------------------------------------
! Array accessors (n = 0 returns the required size)
!----------------------------------------------------------------------------------------------------------------------
    !> Per-water real arrays by key, in aqueous phase species order for keys 1-4:
    !>  1 concentrations, 2 activities, 3 log10 activity coefficients, 4 initial concentrations (waters_init),
    !>  5 conc_mix (conservative mix), 6 conc_hat (Newton input), 7 equilibrium reaction rates,
    !>  8 kinetic reaction rates, 9 mineral saturation indices (chem_syst mineral order), 10 mineral-to-pore volume
    !>  ratios of the linked solid, 11 concentrations of the linked solid chemistry, 12 reactive surfaces of the solid,
    !>  13 cumulative kinetic reaction amounts, 14 cumulative equilibrium reaction amounts,
    !>  15 equilibrium reaction rates of the linked solid (zone minerals then exchange cations), 16 kinetic mineral
    !>  reaction rates of the linked solid (mineral zone kinetic minerals), 17 cumulative equilibrium reaction amounts
    !>  of the solid, 18 cumulative kinetic reaction amounts of the solid
    function remix_get_water_array(handle, i_water, key, buf, n) bind(C, name='remix_get_water_array') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: i_water
        integer(c_int), value :: key
        real(c_double), intent(inout) :: buf(*)
        integer(c_int), value :: n
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        type(aqueous_chemistry_c), pointer :: w
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_WATERS)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        if (n < 0) then
            call set_error('negative buffer size')
            ierr = REMIX_ERR_ARGUMENT
            return
        end if
        if (key == 4) then
            if (.not. allocated(sim%rt%chemistry%waters_init)) then
                call set_error('initial waters not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (i_water < 1 .or. i_water > size(sim%rt%chemistry%waters_init)) then
                call set_error('water index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            w => sim%rt%chemistry%waters_init(i_water)
        else
            w => get_water(sim, int(i_water))
            if (.not. associated(w)) then
                ierr = REMIX_ERR_INDEX
                return
            end if
        end if
        select case (key)
        case (1, 4)
            if (.not. allocated(w%concentrations)) then
                ierr = unavailable('concentrations')
                return
            end if
            ierr = copy_aq_species_array(w, w%concentrations, buf, int(n))
        case (2)
            if (.not. allocated(w%activities)) then
                ierr = unavailable('activities')
                return
            end if
            ierr = copy_aq_species_array(w, w%activities, buf, int(n))
        case (3)
            if (.not. allocated(w%log_act_coeffs)) then
                ierr = unavailable('log_act_coeffs')
                return
            end if
            ierr = copy_aq_species_array(w, w%log_act_coeffs, buf, int(n))
        case (5)
            if (.not. allocated(w%conc_mix)) then
                ierr = unavailable('conc_mix')
                return
            end if
            ierr = copy_real_array(w%conc_mix, buf, int(n))
        case (6)
            if (.not. allocated(w%conc_hat)) then
                ierr = unavailable('conc_hat')
                return
            end if
            ierr = copy_real_array(w%conc_hat, buf, int(n))
        case (7)
            if (.not. allocated(w%rxn_rate_eq)) then
                ierr = unavailable('rxn_rate_eq')
                return
            end if
            ierr = copy_real_array(w%rxn_rate_eq, buf, int(n))
        case (8)
            if (.not. allocated(w%rxn_rate_kin)) then
                ierr = unavailable('rxn_rate_kin')
                return
            end if
            ierr = copy_real_array(w%rxn_rate_kin, buf, int(n))
        case (9)
            if (.not. allocated(w%saturation_mins)) then
                ierr = unavailable('saturation_mins')
                return
            end if
            ierr = copy_real_array(w%saturation_mins, buf, int(n))
        case (10, 11, 12, 15, 16, 17, 18)
            if (.not. associated(w%solid_chemistry)) then
                ierr = unavailable('solid_chemistry')
                return
            end if
            select case (key)
            case (10)
                if (.not. allocated(w%solid_chemistry%min_pore_vol_ratios)) then
                    ierr = unavailable('min_pore_vol_ratios')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%min_pore_vol_ratios, buf, int(n))
            case (11)
                if (.not. allocated(w%solid_chemistry%concentrations)) then
                    ierr = unavailable('solid concentrations')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%concentrations, buf, int(n))
            case (12)
                if (.not. allocated(w%solid_chemistry%react_surfaces)) then
                    ierr = unavailable('react_surfaces')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%react_surfaces, buf, int(n))
            case (15)
                if (.not. allocated(w%solid_chemistry%rxn_rate_eq)) then
                    ierr = unavailable('solid rxn_rate_eq')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%rxn_rate_eq, buf, int(n))
            case (16)
                if (.not. allocated(w%solid_chemistry%rxn_rate_kin)) then
                    ierr = unavailable('solid rxn_rate_kin')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%rxn_rate_kin, buf, int(n))
            case (17)
                if (.not. allocated(w%solid_chemistry%cum_rxn_amnt_eq)) then
                    ierr = unavailable('solid cum_rxn_amnt_eq')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%cum_rxn_amnt_eq, buf, int(n))
            case (18)
                if (.not. allocated(w%solid_chemistry%cum_rxn_amnt_kin)) then
                    ierr = unavailable('solid cum_rxn_amnt_kin')
                    return
                end if
                ierr = copy_real_array(w%solid_chemistry%cum_rxn_amnt_kin, buf, int(n))
            end select
        case (13)
            if (.not. allocated(w%cum_rxn_amnt_kin)) then
                ierr = unavailable('cum_rxn_amnt_kin')
                return
            end if
            ierr = copy_real_array(w%cum_rxn_amnt_kin, buf, int(n))
        case (14)
            if (.not. allocated(w%cum_rxn_amnt_eq)) then
                ierr = unavailable('cum_rxn_amnt_eq')
                return
            end if
            ierr = copy_real_array(w%cum_rxn_amnt_eq, buf, int(n))
        case default
            call set_error('unknown water array key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    contains
        function unavailable(what) result(code)
            character(len=*), intent(in) :: what
            integer(c_int) :: code
            call set_error(what//' not allocated for this water')
            code = REMIX_ERR_UNAVAILABLE
        end function
    end function

    !> Water type i: 1 concentrations, 2 activities (aqueous phase species order)
    function remix_get_wat_type_array(handle, i_type, key, buf, n) bind(C, name='remix_get_wat_type_array') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: i_type
        integer(c_int), value :: key
        real(c_double), intent(inout) :: buf(*)
        integer(c_int), value :: n
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_CHEM_READ)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        if (n < 0) then
            call set_error('negative buffer size')
            ierr = REMIX_ERR_ARGUMENT
            return
        end if
        if (i_type < 1 .or. i_type > sim%rt%chemistry%num_wat_types) then
            call set_error('water type index out of range')
            ierr = REMIX_ERR_INDEX
            return
        end if
        associate (w => sim%rt%chemistry%wat_types(i_type))
        select case (key)
        case (1)
            if (.not. allocated(w%concentrations)) then
                call set_error('water type concentrations not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_aq_species_array(w, w%concentrations, buf, int(n))
        case (2)
            if (.not. allocated(w%activities)) then
                call set_error('water type activities not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_aq_species_array(w, w%activities, buf, int(n))
        case default
            call set_error('unknown water type array key')
            ierr = REMIX_ERR_ARGUMENT
        end select
        end associate
    end function

    !> Transport real arrays by key: 1 cell coordinates (num_cells*dim, cell-major: x1,[y1],x2,[y2],...),
    !> 2 porosity, 3 flux at cell centres (x), 4 flux at cell centres (y, 2D only), 5 time steps Delta_t(1..Num_time),
    !> 6 concentration mixing ratios of column i (index argument), 7 reaction mixing ratios of column i,
    !> 8 dense domain concentration mixing ratios mixing_ratios_mat_conc_mesh (N x N, column-major, column i = target i),
    !> 9 dense boundary concentration mixing ratios mixing_ratios_mat_conc_bd (N x 2: inflow, outflow; column-major),
    !> 10 dense reaction mixing ratios A_mat_inv (N x N, column-major, row i = target i)
    function remix_get_transport_array(handle, key, index, buf, n) bind(C, name='remix_get_transport_array') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: key
        integer(c_int), value :: index
        real(c_double), intent(inout) :: buf(*)
        integer(c_int), value :: n
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        class(PDE_transient_c), pointer :: tpt
        class(tpt_props_heterog_1D_c), pointer :: props
        integer :: i, k, dim, ncell, total
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (.not. check_stage(sim, STAGE_TRANSPORT)) then
            ierr = REMIX_ERR_STAGE
            return
        end if
        if (n < 0) then
            call set_error('negative buffer size')
            ierr = REMIX_ERR_ARGUMENT
            return
        end if
        call get_transport(sim, tpt, props)
        select case (key)
        case (1)
            if (.not. allocated(tpt%spatial_discr%targets)) then
                call set_error('mesh targets not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ncell = size(tpt%spatial_discr%targets)
            dim = size(tpt%spatial_discr%targets(1)%coord)
            total = ncell*dim
            if (n == 0) then
                ierr = int(total, c_int)
                return
            end if
            if (n < total) then
                call set_error('buffer too small')
                ierr = REMIX_ERR_BUFFER
                return
            end if
            do i = 1, ncell
                do k = 1, dim
                    buf((i-1)*dim+k) = tpt%spatial_discr%targets(i)%coord(k)
                end do
            end do
            ierr = REMIX_OK
        case (2)
            if (.not. allocated(props%porosity)) then
                call set_error('porosity not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_array(props%porosity, buf, int(n))
        case (3)
            if (.not. allocated(props%flux_cent)) then
                call set_error('flux_cent not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_array(props%flux_cent, buf, int(n))
        case (4)
            ierr = copy_flux_y(sim, buf, int(n))
        case (5)
            total = tpt%time_discr%Num_time
            if (n == 0) then
                ierr = int(total, c_int)
                return
            end if
            if (n < total) then
                call set_error('buffer too small')
                ierr = REMIX_ERR_BUFFER
                return
            end if
            do i = 1, total
                buf(i) = tpt%time_discr%get_Delta_t(i)
            end do
            ierr = REMIX_OK
        case (6)
            if (.not. allocated(tpt%mixing_ratios_conc%cols)) then
                call set_error('mixing_ratios_conc not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (index < 1 .or. index > size(tpt%mixing_ratios_conc%cols)) then
                call set_error('mixing ratios column index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            if (.not. allocated(tpt%mixing_ratios_conc%cols(index)%col_1)) then
                call set_error('mixing ratios column not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_array(tpt%mixing_ratios_conc%cols(index)%col_1, buf, int(n))
        case (7)
            if (.not. allocated(tpt%mixing_ratios_R%cols)) then
                call set_error('mixing_ratios_R not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            if (index < 1 .or. index > size(tpt%mixing_ratios_R%cols)) then
                call set_error('mixing ratios column index out of range')
                ierr = REMIX_ERR_INDEX
                return
            end if
            if (.not. allocated(tpt%mixing_ratios_R%cols(index)%col_1)) then
                call set_error('mixing ratios column not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_array(tpt%mixing_ratios_R%cols(index)%col_1, buf, int(n))
        case (8)
            if (.not. allocated(tpt%mixing_ratios_mat_conc_mesh)) then
                call set_error('mixing_ratios_mat_conc_mesh not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_matrix(tpt%mixing_ratios_mat_conc_mesh, buf, int(n))
        case (9)
            if (.not. allocated(tpt%mixing_ratios_mat_conc_bd)) then
                call set_error('mixing_ratios_mat_conc_bd not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_matrix(tpt%mixing_ratios_mat_conc_bd, buf, int(n))
        case (10)
            if (.not. allocated(tpt%A_mat_inv)) then
                call set_error('A_mat_inv not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_real_matrix(tpt%A_mat_inv, buf, int(n))
        case default
            call set_error('unknown transport array key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    end function

    !> y flux at cell centres of the 2D transport properties
    function copy_flux_y(sim, buf, n) result(ierr)
        type(remix_sim_t), pointer :: sim
        real(c_double), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        ierr = REMIX_ERR_UNAVAILABLE
        select type (rt => sim%rt)
        type is (RT_2D_transient_c)
            if (.not. allocated(rt%transport%tpt_props_heterog%flux_cent_y)) then
                call set_error('flux_cent_y not allocated')
                return
            end if
            ierr = copy_real_array(rt%transport%tpt_props_heterog%flux_cent_y, buf, n)
        class default
            call set_error('y flux only available in 2D')
        end select
    end function

    !> Integer arrays by key: 1 tar_wat_indices (domain target waters, 1-based indices into waters),
    !> 2 bd_waters_indices, 3 ext_waters_indices, 4 mixing water indices of column i (index argument),
    !> 5 BC labels, 6 output time steps (chem_out_options), 7 water type index of each water
    function remix_get_int_array(handle, key, index, buf, n) bind(C, name='remix_get_int_array') result(ierr)
        type(c_ptr), value :: handle
        integer(c_int), value :: key
        integer(c_int), value :: index
        integer(c_int), intent(inout) :: buf(*)
        integer(c_int), value :: n
        integer(c_int) :: ierr
        type(remix_sim_t), pointer :: sim
        class(PDE_transient_c), pointer :: tpt
        class(tpt_props_heterog_1D_c), pointer :: props
        sim => get_sim(handle)
        if (.not. associated(sim)) then
            ierr = REMIX_ERR_HANDLE
            return
        end if
        if (n < 0) then
            call set_error('negative buffer size')
            ierr = REMIX_ERR_ARGUMENT
            return
        end if
        select case (key)
        case (1, 2, 3, 7)
            if (.not. check_stage(sim, STAGE_WATERS)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            associate (chem => sim%rt%chemistry)
            select case (key)
            case (1)
                if (.not. allocated(chem%tar_wat_indices)) then
                    call set_error('tar_wat_indices not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                ierr = copy_int_array(chem%tar_wat_indices, buf, int(n))
            case (2)
                if (.not. allocated(chem%bd_waters_indices)) then
                    call set_error('bd_waters_indices not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                ierr = copy_int_array(chem%bd_waters_indices, buf, int(n))
            case (3)
                if (.not. allocated(chem%ext_waters_indices)) then
                    call set_error('ext_waters_indices not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                ierr = copy_int_array(chem%ext_waters_indices, buf, int(n))
            case (7)
                if (.not. allocated(chem%wat_type_indices)) then
                    call set_error('wat_type_indices not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                ierr = copy_int_array(chem%wat_type_indices, buf, int(n))
            end select
            end associate
        case (4, 5)
            if (.not. check_stage(sim, STAGE_TRANSPORT)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            call get_transport(sim, tpt, props)
            if (key == 4) then
                if (.not. allocated(tpt%mix_conc_indices%cols)) then
                    call set_error('mix_conc_indices not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                if (index < 1 .or. index > size(tpt%mix_conc_indices%cols)) then
                    call set_error('mixing indices column out of range')
                    ierr = REMIX_ERR_INDEX
                    return
                end if
                if (.not. allocated(tpt%mix_conc_indices%cols(index)%col_1)) then
                    call set_error('mixing indices column not allocated')
                    ierr = REMIX_ERR_UNAVAILABLE
                    return
                end if
                ierr = copy_int_array(tpt%mix_conc_indices%cols(index)%col_1, buf, int(n))
            else
                ierr = copy_bc_labels(sim, buf, int(n))
            end if
        case (6)
            if (.not. check_stage(sim, STAGE_CHEM_READ)) then
                ierr = REMIX_ERR_STAGE
                return
            end if
            if (.not. allocated(sim%rt%chemistry%chem_out_options%time_steps)) then
                call set_error('output time steps not allocated')
                ierr = REMIX_ERR_UNAVAILABLE
                return
            end if
            ierr = copy_int_array(sim%rt%chemistry%chem_out_options%time_steps, buf, int(n))
        case default
            call set_error('unknown integer array key')
            ierr = REMIX_ERR_ARGUMENT
        end select
    end function

    !> Boundary condition labels of the transport object (1 Dirichlet, 2 Neumann, 3 Robin)
    function copy_bc_labels(sim, buf, n) result(ierr)
        type(remix_sim_t), pointer :: sim
        integer(c_int), intent(inout) :: buf(*)
        integer, intent(in) :: n
        integer(c_int) :: ierr
        ierr = REMIX_ERR_UNAVAILABLE
        select type (rt => sim%rt)
        type is (RT_1D_transient_c)
            if (.not. allocated(rt%transport%BCs%labels)) then
                call set_error('BC labels not allocated')
                return
            end if
            ierr = copy_int_array(rt%transport%BCs%labels, buf, n)
        type is (RT_2D_transient_c)
            if (.not. allocated(rt%transport%BCs%labels)) then
                call set_error('BC labels not allocated')
                return
            end if
            ierr = copy_int_array(rt%transport%BCs%labels, buf, n)
        end select
    end function

end module remix_capi_m
