! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_common

    use opentrustregion_core, only: &
        rp, ip, kw_len, settings_type, solver_settings_type, solver_state_type, &
        update_orbs_type, obj_func_type, hess_x_type, precond_type, precond_pd_type, &
        project_type, get_extra_trial_vectors_type, conv_check_type, logger_type

    implicit none

    ! settings shared by the extensions parameterizing the orbitals in an orbital basis
    type, extends(settings_type) :: orbital_settings_type
    end type

    ! settings of the orbital bases, which the orbital objects hold: how the static
    ! part of the Hessian enters the preconditioners and the extra trial vectors, which
    ! every orbital basis offers through its exact eigendecomposition ("exact") or that
    ! of its diagonal approximation ("diagonal"), the parameter basis with the diagonal
    ! of the Hessian as eigenvalues, which products with the density and Fock matrices
    ! give; a basis may add options of its own and chooses the default, so that the
    ! sentinel "none" stands for it until the sanity check of the factory resolves it
    type, extends(orbital_settings_type) :: orbital_basis_settings_type
        character(len=kw_len) :: static_hess_eigen = "none"
    end type

    ! callback functions and host context a factory found at one level of the solver
    ! settings before it wired its own, to which the callback functions it wired
    ! forward the roles its extension does not provide, together with the Hessian
    ! linear transformation the host's orbital update returned last
    type :: host_record_type
        class(*), pointer :: context => null()
        procedure(update_orbs_type), pointer, nopass :: update_orbs => null()
        procedure(obj_func_type), pointer, nopass :: obj_func => null()
        procedure(hess_x_type), pointer, nopass :: hess_x => null()
        procedure(precond_type), pointer, nopass :: precond => null()
        procedure(precond_pd_type), pointer, nopass :: precond_pd => null()
        procedure(project_type), pointer, nopass :: project => null()
        procedure(get_extra_trial_vectors_type), pointer, nopass :: &
            get_extra_trial_vectors => null()
        procedure(conv_check_type), pointer, nopass :: conv_check => null()
        procedure(hess_x_type), pointer, nopass :: stability_hess_x => null()
        procedure(logger_type), pointer, nopass :: logger => null()
    end type

    ! one level of an extension object, that of the solver or of its stability check,
    ! which the factory makes the context of the solver settings or their stability
    ! check settings, so that the callback functions it wires find the level that calls
    ! them, holding the object and the host record of the level
    type :: extension_level_type
        class(extension_type), pointer :: extension => null()
        type(host_record_type) :: host = host_record_type()
    end type

    ! roles an extension object performs itself, which have to be exactly those whose
    ! type-bound procedures its type overrides: the C wrappers of the other roles
    ! forward straight to the host's C functions, and the factory wires the role
    ! callback functions of the roles of the solver settings it performs also where the
    ! host provided none
    type :: provided_roles_type
        logical :: update_orbs = .false., obj_func = .false., hess_x = .false., &
                   precond = .false., precond_pd = .false., project = .false., &
                   get_extra_trial_vectors = .false.
    end type

    ! object of an extension, holding the number of parameters, the levels of the
    ! solver and of its stability check, the roles it performs itself, the origin with
    ! which it tags the errors it detects itself (none for an object no factory set up)
    ! and the state of the solver, which the host keeps current, whose type-bound
    ! procedures perform its roles, by default forwarding to the host record of the
    ! level they receive as context
    type, abstract :: extension_type
        integer(ip) :: n_param, error_origin = 0
        type(extension_level_type) :: solver_level, stability_level
        type(provided_roles_type) :: provides
        type(solver_state_type), pointer :: state => null()
    contains
        procedure :: update_orbs => update_orbs_extension
        procedure :: obj_func => obj_func_extension
        procedure :: hess_x => hess_x_extension
        procedure :: precond => precond_extension
        procedure :: precond_pd => precond_pd_extension
        procedure :: project => project_extension
        procedure :: get_extra_trial_vectors => get_extra_trial_vectors_extension
        procedure :: wire_solver_settings => wire_solver_settings_extension
    end type

    ! extension object owned by solver settings
    type :: owned_extension_type
        class(extension_type), allocatable :: object
    end type

    ! solver settings which own the extension objects wired into them, in the order of
    ! their wiring, so that the objects are freed with the settings, while the solver's
    ! copy of the settings takes only the parent part and therefore never copies them;
    ! only their wiring changes the list of objects, which hosts never modify
    type, extends(solver_settings_type) :: extension_solver_settings_type
        type(owned_extension_type), allocatable :: extensions(:)
    contains
        procedure :: wire => wire_extension_solver_settings
    end type

    ! largest rotation of a pair of orbitals, pi / 4, that a step of an orbital basis
    ! or density QN object may contain
    real(rp), parameter :: max_orbital_rotation = atan(1.0_rp)

    ! smallest orbital energy difference, in Hartree, that the positive-definite
    ! preconditioners of the orbital bases and density QN divide by; it is absolute
    ! since small orbital energy differences are similar for all molecules, while the
    ! largest ones are those of the core orbitals and grow with the nuclear charge
    real(rp), parameter :: min_orbital_energy_diff = 0.1_rp

    ! relative threshold below which the SR1 updates of rotation QN and S-GEK skip a
    ! pair, of the denominator s^T (y - B s) relative to |s| |y - B s| (Nocedal &
    ! Wright, Numerical Optimization, Eq. 6.26)

    real(rp), parameter :: sr1_skip_thresh = 1e-8_rp

    ! relative threshold below which the BFGS updates of rotation QN and S-GEK skip a
    ! pair, of the curvatures s^T y relative to |s| |y| and s^T B s relative to
    ! |s| |B s|
    real(rp), parameter :: bfgs_skip_thresh = 1e-8_rp

    ! warning for orbital bases set up without a density matrix evaluating function
    character(len=*), parameter :: evaluate_dm_missing_warning_msg = &
        "No density matrix evaluating function was given, so the orbital updating "// &
        "function, objective function and Hessian linear transformation of the "// &
        "orbital basis are not available and return an error when called."

    ! error origins of the host's callback functions several extensions share: the
    ! density matrix evaluating and response functions of the orbital bases, the
    ! initial Hessian and the objective function that also returns the gradient at a
    ! trial point
    integer(ip), parameter :: error_evaluate_dm = 7100, error_get_response = 7200, &
                              error_init_hess = 7400, error_obj_func_grad = 7600

    ! create function pointers to ensure that routines comply with interface
    procedure(update_orbs_type), pointer :: update_orbs_callback_ptr => &
        update_orbs_callback
    procedure(obj_func_type), pointer :: obj_func_callback_ptr => obj_func_callback
    procedure(hess_x_type), pointer :: hess_x_callback_ptr => hess_x_callback
    procedure(precond_type), pointer :: precond_callback_ptr => precond_callback
    procedure(precond_pd_type), pointer :: precond_pd_callback_ptr => &
        precond_pd_callback
    procedure(project_type), pointer :: project_callback_ptr => project_callback
    procedure(get_extra_trial_vectors_type), pointer :: &
        get_extra_trial_vectors_callback_ptr => get_extra_trial_vectors_callback
    procedure(conv_check_type), pointer :: conv_check_callback_ptr => &
        conv_check_callback
    procedure(hess_x_type), pointer :: stability_hess_x_callback_ptr => &
        stability_hess_x_callback
    procedure(logger_type), pointer :: logger_callback_ptr => logger_callback

    ! density matrix evaluating functions and the response functions they return, with
    ! which the orbital bases evaluate the exact Hessian
    abstract interface
        subroutine get_response_cs_type(dm, response, error, context)
            import :: rp, ip

            real(rp), intent(in), target, contiguous :: dm(:, :)
            real(rp), intent(out), target, contiguous :: response(:, :)
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine get_response_cs_type
    end interface

    abstract interface
        subroutine get_response_os_type(dm, response, error, context)
            import :: rp, ip

            real(rp), intent(in), target :: dm(:, :, :)
            real(rp), intent(out), target :: response(:, :, :)
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine get_response_os_type
    end interface

    abstract interface
        subroutine evaluate_dm_cs_type(dm, energy, fock, get_response_funptr, error, &
                                       context)
            import :: rp, ip, get_response_cs_type

            real(rp), intent(in), target, contiguous :: dm(:, :)
            real(rp), intent(out) :: energy
            real(rp), intent(out), optional, target, contiguous :: fock(:, :)
            procedure(get_response_cs_type), intent(out), optional, pointer :: &
                get_response_funptr
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine evaluate_dm_cs_type
    end interface

    abstract interface
        subroutine evaluate_dm_os_type(dm, energy, fock, get_response_funptr, error, &
                                       context)
            import :: rp, ip, get_response_os_type

            real(rp), intent(in), target :: dm(:, :, :)
            real(rp), intent(out) :: energy
            real(rp), intent(out), optional, target :: fock(:, :, :)
            procedure(get_response_os_type), intent(out), optional, pointer :: &
                get_response_funptr
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine evaluate_dm_os_type
    end interface

    ! objective function that also returns the gradient at a trial point, a callback of
    ! the settings of the extensions learning from trial points
    abstract interface
        function obj_func_grad_type(kappa, grad, error, context) result(func)
            import :: rp, ip

            real(rp), intent(in), target :: kappa(:)
            real(rp), intent(out), target :: grad(:)
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
            real(rp) :: func

        end function obj_func_grad_type
    end interface

    ! orbital basis in which the orbital rotations are parameterized, an extension
    ! object holding the quantities every basis has together with the density matrix
    ! evaluating functions and the response functions they return, with which the basis
    ! evaluates the exact Hessian, whose type-bound procedures perform the operations
    ! every basis provides: moving the current orbitals, the gradient and Hessian
    ! diagonal at the current density, the response at the current density, and the
    ! eigendecomposition of the static part of the Hessian with the preconditioners and
    ! extra trial vectors built from it
    type, abstract, extends(extension_type) :: orbital_basis_type
        type(orbital_basis_settings_type) :: settings
        integer(ip) :: n_ao, n_particle
        real(rp) :: energy
        real(rp), pointer, contiguous :: dm_ao(:, :, :) => null()
        real(rp), allocatable :: grad(:), h_diag(:)
        logical :: evaluation_stale = .true., response_stale = .true., &
                   hess_eigen_stale = .true.
        procedure(evaluate_dm_cs_type), pointer, nopass :: evaluate_dm_cs => null()
        procedure(get_response_cs_type), pointer, nopass :: get_response_cs => null()
        procedure(evaluate_dm_os_type), pointer, nopass :: evaluate_dm_os => null()
        procedure(get_response_os_type), pointer, nopass :: get_response_os => null()
    contains
        procedure(rotate_orbitals_basis_type), deferred :: rotate_orbitals
        procedure(calculate_grad_h_diag_basis_type), deferred :: calculate_grad_h_diag
        procedure(refresh_hess_eigen_basis_type), deferred :: refresh_hess_eigen
        procedure(rotate_hess_eigenbasis_basis_type), deferred :: &
            rotate_to_hess_eigenbasis
        procedure(rotate_hess_eigenbasis_basis_type), deferred :: &
            rotate_from_hess_eigenbasis
        procedure(get_hess_eigval_pairs_basis_type), deferred :: get_hess_eigval_pairs
        procedure :: check_evaluate_dm => check_evaluate_dm_orbital_basis
        procedure :: refresh_response => refresh_response_orbital_basis
        procedure :: apply_static_inverse => apply_static_inverse_orbital_basis
        procedure :: precond => precond_orbital_basis
        procedure :: precond_pd => precond_pd_orbital_basis
        procedure :: fill_extra_trial_vectors => fill_extra_trial_vectors_orbital_basis
    end type

    abstract interface
        subroutine rotate_orbitals_basis_type(self, kappa, error)
            import :: orbital_basis_type, rp, ip

            class(orbital_basis_type), intent(inout) :: self
            real(rp), intent(in) :: kappa(:)
            integer(ip), intent(out) :: error
        end subroutine rotate_orbitals_basis_type

        subroutine calculate_grad_h_diag_basis_type(self, fock)
            import :: orbital_basis_type, rp

            class(orbital_basis_type), intent(inout) :: self
            real(rp), intent(in) :: fock(:, :, :)
        end subroutine calculate_grad_h_diag_basis_type

        subroutine refresh_hess_eigen_basis_type(self, error)
            import :: orbital_basis_type, ip

            class(orbital_basis_type), intent(inout) :: self
            integer(ip), intent(out) :: error
        end subroutine refresh_hess_eigen_basis_type

        function rotate_hess_eigenbasis_basis_type(self, vector) result(rotated)
            import :: orbital_basis_type, rp

            class(orbital_basis_type), intent(in) :: self
            real(rp), intent(in) :: vector(:)
            real(rp), allocatable :: rotated(:)
        end function rotate_hess_eigenbasis_basis_type

        function get_hess_eigval_pairs_basis_type(self) result(eigval_pairs)
            import :: orbital_basis_type, rp

            class(orbital_basis_type), intent(in) :: self
            real(rp), allocatable :: eigval_pairs(:)
        end function get_hess_eigval_pairs_basis_type
    end interface

contains

    subroutine wire_solver_settings_extension(self, solver_settings, settings, error, &
                                              update_orbs, obj_func)
        !
        ! this subroutine saves the callback functions and host contexts of the solver
        ! settings and their stability check settings and, for an object wrapping the
        ! host's, the host's orbital update and objective function in the host records
        ! of the levels of the object, and wires the role callback function of every
        ! role the host provided or the object performs into the settings, with the
        ! level as their context, after refusing an orbital update or objective
        ! function of the host for settings a factory wired, or one a factory returned
        ! for settings no factory wired
        !
        use opentrustregion_core, only: stability_settings_type, &
                                        inherit_solver_callbacks, verbosity_error

        class(extension_type), intent(inout), target :: self
        type(solver_settings_type), intent(inout), target :: solver_settings
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error
        procedure(update_orbs_type), intent(in), pointer, optional :: update_orbs
        procedure(obj_func_type), intent(in), pointer, optional :: obj_func

        type(stability_settings_type), pointer :: nested
        type(solver_settings_type) :: inherited
        logical :: wired, wire_nested

        ! initialize error flag
        error = 0

        ! the orbital update and objective function the object wraps have to be those
        ! the factory that wired the settings last returned, which reach its object
        ! through the context of the settings, or the host's own for settings no
        ! factory wired, since the host's own would otherwise receive the level of that
        ! object as context and the returned ones the host's context
        wired = associated(extension_level(solver_settings%context))
        if (present(update_orbs)) then
            if (associated(update_orbs, update_orbs_callback) .neqv. wired) error = 1
        end if
        if (present(obj_func)) then
            if (associated(obj_func, obj_func_callback) .neqv. wired) error = 1
        end if
        if (error /= 0) then
            call settings%log("The orbital updating function and the objective "// &
                              "function have to be those the factory that wired "// &
                              "the solver settings last returned, or the host's "// &
                              "own for settings no factory wired.", verbosity_error, &
                              .true.)
            return
        end if

        ! save the host's callback functions and context of the solver in the level of
        ! the solver
        self%solver_level = extension_level_type()
        self%solver_level%extension => self
        associate (host => self%solver_level%host)
            host%context => solver_settings%context
            if (present(update_orbs)) host%update_orbs => update_orbs
            if (present(obj_func)) host%obj_func => obj_func
            host%precond => solver_settings%precond
            host%precond_pd => solver_settings%precond_pd
            host%project => solver_settings%project
            host%get_extra_trial_vectors => solver_settings%get_extra_trial_vectors
            host%conv_check => solver_settings%conv_check
            host%stability_hess_x => solver_settings%stability_hess_x
            host%logger => solver_settings%logger
        end associate

        ! save those of the stability check in its level, inheriting the solver's
        ! preconditioner, projection, logging function and context where the nested
        ! settings provide none, as the solver lets them, and the Hessian linear
        ! transformation of the stability check the solver settings hold, which the
        ! stability check calls with its own context
        inherited = solver_settings
        call inherit_solver_callbacks(inherited)
        self%stability_level = extension_level_type()
        self%stability_level%extension => self
        associate (host => self%stability_level%host, &
                   stability => inherited%stability_settings)
            host%context => stability%context
            host%precond => stability%precond
            host%project => stability%project
            host%logger => stability%logger
            host%get_extra_trial_vectors => stability%get_extra_trial_vectors
            host%stability_hess_x => solver_settings%stability_hess_x
            host%conv_check => stability%conv_check
        end associate

        ! wire the role callback functions of the roles the host provided or the object
        ! performs into the solver settings, leaving the others unset, since some change
        ! the algorithm by being set
        solver_settings%context => self%solver_level
        associate (host => self%solver_level%host, provides => self%provides)
            solver_settings%precond => null()
            if (associated(host%precond) .or. provides%precond) &
                solver_settings%precond => precond_callback
            solver_settings%precond_pd => null()
            if (associated(host%precond_pd) .or. provides%precond_pd) &
                solver_settings%precond_pd => precond_pd_callback
            solver_settings%project => null()
            if (associated(host%project) .or. provides%project) &
                solver_settings%project => project_callback
            solver_settings%get_extra_trial_vectors => null()
            if (associated(host%get_extra_trial_vectors) .or. &
                provides%get_extra_trial_vectors) &
                solver_settings%get_extra_trial_vectors => &
                get_extra_trial_vectors_callback
            solver_settings%conv_check => null()
            if (associated(host%conv_check)) &
                solver_settings%conv_check => conv_check_callback
            solver_settings%stability_hess_x => null()
            if (associated(host%stability_hess_x)) &
                solver_settings%stability_hess_x => stability_hess_x_callback
            solver_settings%logger => null()
            if (associated(host%logger)) solver_settings%logger => logger_callback
        end associate

        ! stability check settings which provide nothing of their own inherit the
        ! callback functions and context of the solver, which forward with the host
        ! context of the solver as before, and are left untouched unless the object
        ! performs a role of the stability check, since it does not inherit the extra
        ! trial vectors, while the others are wired like the solver settings with the
        ! level of the stability check as context
        nested => solver_settings%stability_settings
        wire_nested = associated(nested%context) .or. associated(nested%precond) .or. &
                      associated(nested%project) .or. associated(nested%logger) .or. &
                      associated(nested%get_extra_trial_vectors) .or. &
                      associated(nested%conv_check) .or. self%provides%precond .or. &
                      self%provides%project .or. self%provides%get_extra_trial_vectors
        if (.not. wire_nested) return
        nested%context => self%stability_level
        associate (host => self%stability_level%host, provides => self%provides)
            nested%precond => null()
            if (associated(host%precond) .or. provides%precond) &
                nested%precond => precond_callback
            nested%project => null()
            if (associated(host%project) .or. provides%project) &
                nested%project => project_callback
            nested%get_extra_trial_vectors => null()
            if (associated(host%get_extra_trial_vectors) .or. &
                provides%get_extra_trial_vectors) &
                nested%get_extra_trial_vectors => get_extra_trial_vectors_callback
            nested%conv_check => null()
            if (associated(host%conv_check)) nested%conv_check => conv_check_callback
            nested%logger => null()
            if (associated(host%logger)) nested%logger => logger_callback
        end associate

    end subroutine wire_solver_settings_extension

    subroutine wire_extension_solver_settings(self, object, solver_state, settings, &
                                              error, update_orbs, obj_func)
        !
        ! this subroutine points a new extension object at the record of the solver
        ! state, wires the solver settings with it and lets them take it over, after
        ! the objects they owned before, so that the objects whose role callback
        ! functions the latest one forwards to live as long as it does and no wired
        ! settings point into an object they do not own; the objects are moved, not
        ! copied, so that pointers into them stay valid, and an object whose wiring
        ! failed stays with the caller
        !
        class(extension_solver_settings_type), intent(inout), target :: self
        class(extension_type), allocatable, intent(inout), target :: object
        type(solver_state_type), intent(inout), target :: solver_state
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error
        procedure(update_orbs_type), intent(in), pointer, optional :: update_orbs
        procedure(obj_func_type), intent(in), pointer, optional :: obj_func

        type(owned_extension_type), allocatable, target :: extensions(:)
        integer(ip) :: n_owned, i

        ! point the object at the record of the state and wire the settings with it
        object%state => solver_state
        call object%wire_solver_settings(self%solver_settings_type, settings, error, &
                                         update_orbs, obj_func)
        if (error /= 0) return

        ! move the objects the settings own and the new one into a longer list
        n_owned = 0
        if (allocated(self%extensions)) n_owned = size(self%extensions)
        allocate(extensions(n_owned + 1))
        do i = 1, n_owned
            call move_alloc(self%extensions(i)%object, extensions(i)%object)
        end do
        call move_alloc(object, extensions(n_owned + 1)%object)
        call move_alloc(extensions, self%extensions)

    end subroutine wire_extension_solver_settings

    recursive subroutine update_orbs_extension(self, kappa, func, grad, h_diag, &
                                               hess_x_funptr, error, context)
        !
        ! this subroutine performs the host's orbital update saved in the level of the
        ! object it receives as context, with the host context of the level, for an
        ! extension that does not provide its own, keeps the Hessian linear
        ! transformation it returns in the host records of both levels, since the
        ! stability check calls it too, and returns the role callback function in its
        ! place, also if only the object provides one
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level
        procedure(hess_x_type), pointer :: host_hess_x_funptr

        ! call the host's orbital update
        level => extension_level(context)
        host_hess_x_funptr => null()
        call level%host%update_orbs(kappa, func, grad, h_diag, host_hess_x_funptr, &
                                    error, level%host%context)

        ! keep the host's Hessian linear transformation and return the role callback
        ! function, through which the solver reaches it with the level as context
        self%solver_level%host%hess_x => host_hess_x_funptr
        self%stability_level%host%hess_x => host_hess_x_funptr
        hess_x_funptr => null()
        if (associated(host_hess_x_funptr) .or. self%provides%hess_x) &
            hess_x_funptr => hess_x_callback

    end subroutine update_orbs_extension

    recursive function obj_func_extension(self, kappa, error, context) result(func)
        !
        ! this function evaluates the host's objective function saved in the level of
        ! the object it receives as context, with the host context of the level, for an
        ! extension that does not provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: func

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        func = level%host%obj_func(kappa, error, level%host%context)

    end function obj_func_extension

    recursive subroutine hess_x_extension(self, x, hess_x, error, context)
        !
        ! this subroutine performs the Hessian linear transformation the host's orbital
        ! update returned last, saved in the level of the object it receives as
        ! context, with the host context of the level, for an extension that does not
        ! provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        call level%host%hess_x(x, hess_x, error, level%host%context)

    end subroutine hess_x_extension

    recursive subroutine precond_extension(self, residual, mu, precond_residual, &
                                           error, context)
        !
        ! this subroutine applies the host's level-shifted preconditioner saved in the
        ! level of the object it receives as context, with the host context of the
        ! level, for an extension that does not provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        call level%host%precond(residual, mu, precond_residual, error, &
                                level%host%context)

    end subroutine precond_extension

    recursive subroutine precond_pd_extension(self, residual, precond_residual, error, &
                                              context)
        !
        ! this subroutine applies the host's positive-definite preconditioner saved in
        ! the level of the object it receives as context, with the host context of the
        ! level, for an extension that does not provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        call level%host%precond_pd(residual, precond_residual, error, &
                                   level%host%context)

    end subroutine precond_pd_extension

    recursive subroutine project_extension(self, vector, error, context)
        !
        ! this subroutine applies the host's projection saved in the level of the
        ! object it receives as context, with the host context of the level, for an
        ! extension that does not provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        call level%host%project(vector, error, level%host%context)

    end subroutine project_extension

    recursive subroutine get_extra_trial_vectors_extension(self, trial_vectors, error, &
                                                           context)
        !
        ! this subroutine returns the extra trial vectors of the host's function saved
        ! in the level of the object it receives as context, with the host context of
        ! the level, for an extension that does not provide its own
        !
        class(extension_type), intent(inout) :: self
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        call level%host%get_extra_trial_vectors(trial_vectors, error, &
                                                level%host%context)

    end subroutine get_extra_trial_vectors_extension

    function extension_level(context) result(level)
        !
        ! this function returns the level of an extension object a callback function
        ! receives as context, or a disassociated pointer for a missing context or one
        ! of another type
        !
        class(*), intent(in), pointer :: context
        type(extension_level_type), pointer :: level

        level => null()
        if (.not. associated(context)) return
        select type (context)
        type is (extension_level_type)
            level => context
        end select

    end function extension_level

    recursive subroutine update_orbs_callback(kappa, func, grad, h_diag, &
                                              hess_x_funptr, error, context)
        !
        ! this subroutine performs the orbital update of the extension object whose
        ! level it receives as context
        !
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            func = 0.0_rp
            hess_x_funptr => null()
            error = 1
            return
        end if
        call level%extension%update_orbs(kappa, func, grad, h_diag, hess_x_funptr, &
                                         error, context)

    end subroutine update_orbs_callback

    recursive function obj_func_callback(kappa, error, context) result(func)
        !
        ! this function evaluates the objective function of the extension object whose
        ! level it receives as context
        !
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: func

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            func = 0.0_rp
            error = 1
            return
        end if
        func = level%extension%obj_func(kappa, error, context)

    end function obj_func_callback

    recursive subroutine hess_x_callback(x, hess_x, error, context)
        !
        ! this subroutine performs the Hessian linear transformation of the extension
        ! object whose level it receives as context
        !
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%extension%hess_x(x, hess_x, error, context)

    end subroutine hess_x_callback

    recursive subroutine precond_callback(residual, mu, precond_residual, error, &
                                          context)
        !
        ! this subroutine applies the level-shifted preconditioner of the extension
        ! object whose level it receives as context
        !
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%extension%precond(residual, mu, precond_residual, error, context)

    end subroutine precond_callback

    recursive subroutine precond_pd_callback(residual, precond_residual, error, context)
        !
        ! this subroutine applies the positive-definite preconditioner of the extension
        ! object whose level it receives as context
        !
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%extension%precond_pd(residual, precond_residual, error, context)

    end subroutine precond_pd_callback

    recursive subroutine project_callback(vector, error, context)
        !
        ! this subroutine applies the projection of the extension object whose level it
        ! receives as context
        !
        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%extension%project(vector, error, context)

    end subroutine project_callback

    recursive subroutine get_extra_trial_vectors_callback(trial_vectors, error, context)
        !
        ! this subroutine returns the extra trial vectors of the extension object whose
        ! level it receives as context
        !
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%extension%get_extra_trial_vectors(trial_vectors, error, context)

    end subroutine get_extra_trial_vectors_callback

    recursive function conv_check_callback(error, context) result(converged)
        !
        ! this function checks the convergence of the solver or of its stability check
        ! with the host's convergence check saved in the level of an extension object
        ! it receives as context, with the host context of the level
        !
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        logical :: converged

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            converged = .false.
            error = 1
            return
        end if
        converged = level%host%conv_check(error, level%host%context)

    end function conv_check_callback

    recursive subroutine stability_hess_x_callback(x, hess_x, error, context)
        !
        ! this subroutine performs the host's Hessian linear transformation of the
        ! stability check saved in the level of an extension object it receives as
        ! context, with the host context of the level
        !
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (.not. associated(level)) then
            error = 1
            return
        end if
        call level%host%stability_hess_x(x, hess_x, error, level%host%context)

    end subroutine stability_hess_x_callback

    recursive subroutine logger_callback(message, context)
        !
        ! this subroutine logs a message with the host's logging function saved in the
        ! level of an extension object it receives as context, with the host context of
        ! the level, and discards it without a level
        !
        character(len=*), intent(in) :: message
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level

        level => extension_level(context)
        if (associated(level)) call level%host%logger(message, level%host%context)

    end subroutine logger_callback

    subroutine invoke_evaluate_dm_cs(evaluate_dm, dm, energy, settings, error_origin, &
                                     error, fock, get_response_funptr)
        !
        ! this subroutine calls the closed-shell density matrix evaluating function of
        ! an orbital basis with the host context of its settings and tags its error
        ! with the origin of the function, counts an energy that is not a number as
        ! infinite and returns an error of its own with the origin of the object if the
        ! function returns no response function although one was requested or a Fock
        ! matrix that is not finite at a finite energy, while an infinite energy, which
        ! rejects the point, leaves the Fock matrix unchecked, since the caller does
        ! not use it then
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
                                                 ieee_value, ieee_positive_inf

        procedure(evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm
        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out) :: energy
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error
        real(rp), intent(out), optional, target, contiguous :: fock(:, :)
        procedure(get_response_cs_type), intent(out), optional, pointer :: &
            get_response_funptr

        ! call the density matrix evaluating function
        call evaluate_dm(dm, energy, fock, get_response_funptr, error, settings%context)
        call add_error_origin(error, error_evaluate_dm, settings)
        if (error /= 0) return

        ! a function which succeeds without providing a requested response function,
        ! which the object needs for the Hessian linear transformation, violates the
        ! interface
        if (present(get_response_funptr)) then
            if (.not. associated(get_response_funptr)) then
                call settings%log("Density matrix evaluating function did not "// &
                                  "provide a response function.", verbosity_error, &
                                  .true.)
                error = 1
                call add_error_origin(error, error_origin, settings)
                return
            end if
        end if

        ! check the result
        if (ieee_is_nan(energy)) energy = ieee_value(energy, ieee_positive_inf)
        if (.not. ieee_is_finite(energy) .or. .not. present(fock)) return
        if (.not. all(ieee_is_finite(fock))) then
            call settings%log("Density matrix evaluating function returned values "// &
                              "that are not finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_evaluate_dm_cs

    subroutine invoke_evaluate_dm_os(evaluate_dm, dm, energy, settings, error_origin, &
                                     error, fock, get_response_funptr)
        !
        ! this subroutine calls the open-shell density matrix evaluating function of an
        ! orbital basis with the host context of its settings and tags its error with
        ! the origin of the function, counts an energy that is not a number as infinite
        ! and returns an error of its own with the origin of the object if the function
        ! returns no response function although one was requested or a Fock matrix that
        ! is not finite at a finite energy, while an infinite energy, which rejects the
        ! point, leaves the Fock matrix unchecked, since the caller does not use it then
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
                                                 ieee_value, ieee_positive_inf

        procedure(evaluate_dm_os_type), intent(in), pointer :: evaluate_dm
        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out) :: energy
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error
        real(rp), intent(out), optional, target :: fock(:, :, :)
        procedure(get_response_os_type), intent(out), optional, pointer :: &
            get_response_funptr

        ! call the density matrix evaluating function
        call evaluate_dm(dm, energy, fock, get_response_funptr, error, settings%context)
        call add_error_origin(error, error_evaluate_dm, settings)
        if (error /= 0) return

        ! a function which succeeds without providing a requested response function,
        ! which the object needs for the Hessian linear transformation, violates the
        ! interface
        if (present(get_response_funptr)) then
            if (.not. associated(get_response_funptr)) then
                call settings%log("Density matrix evaluating function did not "// &
                                  "provide a response function.", verbosity_error, &
                                  .true.)
                error = 1
                call add_error_origin(error, error_origin, settings)
                return
            end if
        end if

        ! check the result
        if (ieee_is_nan(energy)) energy = ieee_value(energy, ieee_positive_inf)
        if (.not. ieee_is_finite(energy) .or. .not. present(fock)) return
        if (.not. all(ieee_is_finite(fock))) then
            call settings%log("Density matrix evaluating function returned values "// &
                              "that are not finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_evaluate_dm_os

    subroutine invoke_get_response_cs(get_response, dm, response, settings, &
                                      error_origin, error)
        !
        ! this subroutine calls the closed-shell response function of an orbital basis
        ! with the host context of its settings and tags its error with the origin of
        ! the function, and returns an error of its own with the origin of the object
        ! if the function returns values that are not finite
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        procedure(get_response_cs_type), intent(in), pointer :: get_response
        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out), target, contiguous :: response(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error

        ! call the response function
        call get_response(dm, response, error, settings%context)
        call add_error_origin(error, error_get_response, settings)
        if (error /= 0) return

        ! check the result
        if (.not. all(ieee_is_finite(response))) then
            call settings%log("Response function returned values that are not "// &
                              "finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_get_response_cs

    subroutine invoke_get_response_os(get_response, dm, response, settings, &
                                      error_origin, error)
        !
        ! this subroutine calls the open-shell response function of an orbital basis
        ! with the host context of its settings and tags its error with the origin of
        ! the function, and returns an error of its own with the origin of the object
        ! if the function returns values that are not finite
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        procedure(get_response_os_type), intent(in), pointer :: get_response
        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out), target :: response(:, :, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error

        ! call the response function
        call get_response(dm, response, error, settings%context)
        call add_error_origin(error, error_get_response, settings)
        if (error /= 0) return

        ! check the result
        if (.not. all(ieee_is_finite(response))) then
            call settings%log("Response function returned values that are not "// &
                              "finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_get_response_os

    subroutine invoke_init_hess(init_hess, x, init_hess_x, settings, error_origin, &
                                error)
        !
        ! this subroutine applies the initial Hessian of the settings with their host
        ! context and tags its error with the origin of the initial Hessian, and
        ! returns an error of its own with the origin of the object if it returns
        ! values that are not finite
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        procedure(hess_x_type), intent(in), pointer :: init_hess
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: init_hess_x(:)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error

        ! apply the initial Hessian
        call init_hess(x, init_hess_x, error, settings%context)
        call add_error_origin(error, error_init_hess, settings)
        if (error /= 0) return

        ! check the result
        if (.not. all(ieee_is_finite(init_hess_x))) then
            call settings%log("Initial Hessian returned values that are not finite.", &
                              verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_init_hess

    subroutine invoke_obj_func_grad(obj_func_grad, kappa, func, grad, settings, &
                                    error_origin, error)
        !
        ! this subroutine calls the objective function of the settings, which also
        ! returns the gradient at the trial point, with their host context and tags its
        ! error with the origin of the function; an energy that is not a number counts
        ! as infinite and leaves the gradient unchecked, as it does for an infinite
        ! energy, which rejects the step, while it returns an error of its own with the
        ! origin of the object for a finite energy whose gradient is not finite
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
                                                 ieee_value, ieee_positive_inf

        procedure(obj_func_grad_type), intent(in), pointer :: obj_func_grad
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error

        ! call the objective function
        func = obj_func_grad(kappa, grad, error, settings%context)
        call add_error_origin(error, error_obj_func_grad, settings)
        if (error /= 0) return

        ! an energy that is not a number counts as infinite, and the gradient of an
        ! infinite energy is not used
        if (ieee_is_nan(func)) func = ieee_value(func, ieee_positive_inf)
        if (.not. ieee_is_finite(func)) return

        ! check the gradient
        if (.not. all(ieee_is_finite(grad))) then
            call settings%log("Objective function returned a gradient that is not "// &
                              "finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_obj_func_grad

    function terms_x(vectors, coeffs, n_terms, x) result(applied)
        !
        ! this function applies the sum of the first n_terms rank-1 terms
        ! coeffs(k) vectors(:, k) vectors(:, k)^T of a quasi-Newton model to a vector
        !
        real(rp), intent(in) :: vectors(:, :), coeffs(:), x(:)
        integer(ip), intent(in) :: n_terms
        real(rp) :: applied(size(x))

        real(rp) :: projections(n_terms)
        external :: dgemv

        ! no terms apply nothing
        applied = 0.0_rp
        if (n_terms == 0) return

        ! the vectors of the terms combined with the projections of the vector onto
        ! them, scaled by their coefficients
        call dgemv("T", size(x, kind=ip), n_terms, 1.0_rp, vectors, &
                   size(vectors, 1, kind=ip), x, 1_ip, 0.0_rp, projections, 1_ip)
        projections = coeffs(:n_terms) * projections
        call dgemv("N", size(x, kind=ip), n_terms, 1.0_rp, vectors, &
                   size(vectors, 1, kind=ip), projections, 1_ip, 0.0_rp, applied, 1_ip)

    end function terms_x

    subroutine sr1_terms(steps, grad_diffs, init_steps, vectors, coeffs, n_terms, kept)
        !
        ! this subroutine returns the rank-1 terms coeffs(k) vectors(:, k)
        ! vectors(:, k)^T of the symmetric rank-1 updates of an initial Hessian B_0
        ! over the pairs of steps s and gradient differences y, from the first to the
        ! last, B_j = B_{j-1} + r r^T / (s^T r) with r = y - B_{j-1} s, the recursive
        ! form of the limited-memory SR1 matrix of Byrd, R.H., Nocedal, J. & Schnabel,
        ! R.B. Mathematical Programming 63, 129–156 (1994),
        ! https://doi.org/10.1007/BF01582063, given B_0 applied to every step, and
        ! which pairs they keep, skipping those whose denominator is too small
        !
        real(rp), intent(in) :: steps(:, :), grad_diffs(:, :), init_steps(:, :)
        real(rp), intent(out) :: vectors(:, :), coeffs(:)
        integer(ip), intent(out) :: n_terms
        logical, intent(out) :: kept(:)

        real(rp), allocatable :: residual(:)
        real(rp) :: denominator
        integer(ip) :: n, j
        real(rp), external :: ddot, dnrm2

        n = size(steps, 1, kind=ip)
        allocate(residual(n))
        n_terms = 0
        kept = .false.
        do j = 1, size(steps, 2, kind=ip)
            ! residual of the secant condition of the updated Hessian so far
            residual = grad_diffs(:, j) - init_steps(:, j) - &
                       terms_x(vectors, coeffs, n_terms, steps(:, j))

            ! skip the pair if the denominator is too small
            denominator = ddot(n, steps(:, j), 1_ip, residual, 1_ip)
            if (abs(denominator) <= sr1_skip_thresh * dnrm2(n, steps(:, j), 1_ip) * &
                dnrm2(n, residual, 1_ip)) cycle

            ! add the term of the pair
            kept(j) = .true.
            n_terms = n_terms + 1
            vectors(:, n_terms) = residual
            coeffs(n_terms) = 1.0_rp / denominator
        end do

    end subroutine sr1_terms

    subroutine bfgs_terms(steps, grad_diffs, init_steps, vectors, coeffs, n_terms, kept)
        !
        ! this subroutine returns the rank-1 terms coeffs(k) vectors(:, k)
        ! vectors(:, k)^T of the BFGS updates of an initial Hessian B_0 over the pairs
        ! of steps s and gradient differences y, from the first to the last,
        ! B_j = B_{j-1} - B_{j-1} s s^T B_{j-1} / (s^T B_{j-1} s) + y y^T / (s^T y),
        ! the recursive form of the limited-memory BFGS matrix of Byrd, R.H., Nocedal,
        ! J. & Schnabel, R.B. Mathematical Programming 63, 129–156 (1994),
        ! https://doi.org/10.1007/BF01582063, given B_0 applied to every step, and
        ! which pairs they keep, skipping those whose curvature along their step, in
        ! the pair or in the updated Hessian so far, is not sufficiently positive,
        ! which keeps the updated Hessian positive definite if B_0 is
        !
        real(rp), intent(in) :: steps(:, :), grad_diffs(:, :), init_steps(:, :)
        real(rp), intent(out) :: vectors(:, :), coeffs(:)
        integer(ip), intent(out) :: n_terms
        logical, intent(out) :: kept(:)

        real(rp), allocatable :: model_step(:)
        real(rp) :: curvature, model_curvature
        integer(ip) :: n, j
        real(rp), external :: ddot, dnrm2

        n = size(steps, 1, kind=ip)
        allocate(model_step(n))
        n_terms = 0
        kept = .false.
        do j = 1, size(steps, 2, kind=ip)
            ! skip the pair if its curvature is not sufficiently positive
            curvature = ddot(n, steps(:, j), 1_ip, grad_diffs(:, j), 1_ip)
            if (curvature <= bfgs_skip_thresh * dnrm2(n, steps(:, j), 1_ip) * &
                dnrm2(n, grad_diffs(:, j), 1_ip)) cycle

            ! skip the pair if the curvature of the updated Hessian so far is not
            ! sufficiently positive
            model_step = init_steps(:, j) + &
                         terms_x(vectors, coeffs, n_terms, steps(:, j))
            model_curvature = ddot(n, steps(:, j), 1_ip, model_step, 1_ip)
            if (model_curvature <= bfgs_skip_thresh * dnrm2(n, steps(:, j), 1_ip) * &
                dnrm2(n, model_step, 1_ip)) cycle

            ! add the two terms of the pair
            kept(j) = .true.
            vectors(:, n_terms + 1) = model_step
            coeffs(n_terms + 1) = -1.0_rp / model_curvature
            vectors(:, n_terms + 2) = grad_diffs(:, j)
            coeffs(n_terms + 2) = 1.0_rp / curvature
            n_terms = n_terms + 2
        end do

    end subroutine bfgs_terms

    subroutine woodbury_x(vectors, coeffs, n_terms, init_inv_vectors, init_inv_x)
        !
        ! this subroutine turns A^-1 x into the inverse of a quasi-Newton model
        ! A + V C V^T, the first n_terms rank-1 terms coeffs(k) vectors(:, k)
        ! vectors(:, k)^T added to A, applied to x by the Sherman-Morrison-Woodbury
        ! formula, (A + V C V^T)^-1 = A^-1 - A^-1 V (C^-1 + V^T A^-1 V)^-1 V^T A^-1,
        ! given A^-1 applied to the vectors, and leaves A^-1 x where the model is
        ! singular
        !
        real(rp), intent(in) :: vectors(:, :), coeffs(:), init_inv_vectors(:, :)
        integer(ip), intent(in) :: n_terms
        real(rp), intent(inout) :: init_inv_x(:)

        real(rp) :: capacitance(n_terms, n_terms), projections(n_terms)
        integer(ip) :: n, k, info, pivots(n_terms)
        external :: dgemm, dgemv, dgesv

        if (n_terms == 0) return

        ! capacitance matrix C^-1 + V^T A^-1 V and projections V^T A^-1 x
        n = size(init_inv_x, kind=ip)
        call dgemm("T", "N", n_terms, n_terms, n, 1.0_rp, vectors, &
                   size(vectors, 1, kind=ip), init_inv_vectors, &
                   size(init_inv_vectors, 1, kind=ip), 0.0_rp, capacitance, n_terms)
        do k = 1, n_terms
            capacitance(k, k) = capacitance(k, k) + 1.0_rp / coeffs(k)
        end do
        call dgemv("T", n, n_terms, 1.0_rp, vectors, size(vectors, 1, kind=ip), &
                   init_inv_x, 1_ip, 0.0_rp, projections, 1_ip)

        ! subtract A^-1 V (C^-1 + V^T A^-1 V)^-1 V^T A^-1 x, unless the model is
        ! singular
        call dgesv(n_terms, 1_ip, capacitance, n_terms, pivots, projections, n_terms, &
                   info)
        if (info /= 0) return
        call dgemv("N", n, n_terms, -1.0_rp, init_inv_vectors, size( &
            init_inv_vectors, 1, kind=ip), projections, 1_ip, 1.0_rp, init_inv_x, 1_ip)

    end subroutine woodbury_x

    subroutine check_evaluate_dm_orbital_basis(self, error)
        !
        ! this subroutine produces an error for an orbital basis set up without a
        ! density matrix evaluating function, whose orbital update, objective function
        ! and Hessian linear transformation need one
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin

        class(orbital_basis_type), intent(in) :: self
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        ! one of the density matrix evaluating functions is set if one was given
        if (associated(self%evaluate_dm_cs) .or. associated(self%evaluate_dm_os)) return
        call self%settings%log("The orbital basis was set up without a density "// &
                               "matrix evaluating function, which this function "// &
                               "needs.", verbosity_error, .true.)
        error = 1
        call add_error_origin(error, self%error_origin, self%settings)

    end subroutine check_evaluate_dm_orbital_basis

    subroutine check_static_hess_eigen(settings, options, error)
        !
        ! this subroutine converts the option of the eigendecomposition of the static
        ! part of the Hessian of the settings of an orbital basis to lowercase,
        ! replaces the sentinel "none" by the default of the orbital basis, the first
        ! of its options, and returns an error with a message if the option is not one
        ! of them
        !
        use opentrustregion_core, only: verbosity_error, string_to_lowercase

        class(orbital_basis_settings_type), intent(inout) :: settings
        character(len=*), intent(in) :: options(:)
        integer(ip), intent(out) :: error

        integer(ip) :: i
        character(len=:), allocatable :: option_list

        ! initialize error flag
        error = 0

        ! convert string to lowercase
        settings%static_hess_eigen = string_to_lowercase(settings%static_hess_eigen)

        ! resolve the default of the orbital basis
        if (settings%static_hess_eigen == "none") &
            settings%static_hess_eigen = options(1)

        ! check for character option
        if (.not. any(settings%static_hess_eigen == options)) then
            option_list = """"//trim(options(1))//""""
            do i = 2, size(options, kind=ip)
                option_list = option_list//", """//trim(options(i))//""""
            end do
            call settings%log("Static Hessian part eigendecomposition option "// &
                              "unknown. Possible values for this orbital basis "// &
                              "are "//option_list//".", verbosity_error, .true.)
            error = 1
        end if

    end subroutine check_static_hess_eigen

    subroutine refresh_response_orbital_basis(self, error)
        !
        ! this subroutine rebuilds the response callbacks at the currently stored
        ! density matrix of the orbital basis
        !
        class(orbital_basis_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        real(rp) :: energy

        ! initialize error flag
        error = 0

        ! rebuild response, the energy is discarded since the caller already holds it
        ! for the current density
        if (associated(self%evaluate_dm_cs)) then
            call invoke_evaluate_dm_cs(self%evaluate_dm_cs, self%dm_ao(:, :, 1), &
                                       energy, self%settings, self%error_origin, &
                                       error, get_response_funptr=self%get_response_cs)
        else
            call invoke_evaluate_dm_os(self%evaluate_dm_os, self%dm_ao, energy, &
                                       self%settings, self%error_origin, error, &
                                       get_response_funptr=self%get_response_os)
        end if
        if (error /= 0) return

        ! the response callbacks were just rebuilt at the current density
        self%response_stale = .false.

    end subroutine refresh_response_orbital_basis

    function apply_static_inverse_orbital_basis(self, vector, level_shift) &
        result(scaled)
        !
        ! this function applies the inverse of the static part of the Hessian,
        ! level-shifted or, without a level shift, with its eigenvalues replaced by
        ! their floored magnitudes, so that it is positive definite, to a vector in its
        ! eigenbasis, whose decomposition has to be up to date
        !
        use opentrustregion_core, only: level_shifted_divisors

        class(orbital_basis_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), intent(in), optional :: level_shift
        real(rp), allocatable :: scaled(:)

        ! divide by the divisors of either inverse
        if (present(level_shift)) then
            scaled = vector / &
                     level_shifted_divisors(self%get_hess_eigval_pairs(), level_shift)
        else
            scaled = vector / positive_definite_divisors(self%get_hess_eigval_pairs(), &
                                                         self%n_particle)
        end if

    end function apply_static_inverse_orbital_basis

    subroutine precond_orbital_basis(self, residual, mu, precond_residual, error, &
                                     context)
        !
        ! this subroutine applies a level-shifted preconditioner based on the static
        ! part of the Hessian of the orbital basis, whose inverse the orbital basis
        ! applies in its eigenbasis or, for its approximations, in the parameter basis
        !
        class(orbital_basis_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! initialize error flag
        error = 0

        ! refresh the eigendecomposition if the static Hessian part has changed
        call self%refresh_hess_eigen(error)
        if (error /= 0) return

        ! rotate residual into the eigenbasis of the static Hessian part, apply the
        ! level-shifted inverse and rotate back to the original basis
        precond_residual = self%rotate_from_hess_eigenbasis( &
            self%apply_static_inverse(self%rotate_to_hess_eigenbasis(residual), mu))

    end subroutine precond_orbital_basis

    subroutine precond_pd_orbital_basis(self, residual, precond_residual, error, &
                                        context)
        !
        ! this subroutine applies the positive-definite preconditioner based on the
        ! static part of the Hessian of the orbital basis, whose inverse the orbital
        ! basis applies in its eigenbasis or, for its approximations, in the parameter
        ! basis
        !
        class(orbital_basis_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! initialize error flag
        error = 0

        ! refresh the eigendecomposition if the static Hessian part has changed
        call self%refresh_hess_eigen(error)
        if (error /= 0) return

        ! rotate residual into the eigenbasis of the static Hessian part, apply the
        ! positive-definite inverse and rotate back to the original basis
        precond_residual = self%rotate_from_hess_eigenbasis( &
            self%apply_static_inverse(self%rotate_to_hess_eigenbasis(residual)))

    end subroutine precond_pd_orbital_basis

    subroutine fill_extra_trial_vectors_orbital_basis(self, eigval_pairs, trial_vectors)
        !
        ! this subroutine fills the extra trial vectors with the rotations belonging to
        ! the most negative of the given eigenvalue pairs of the static part of the
        ! Hessian, in increasing order, rotated out of its eigenbasis
        !
        class(orbital_basis_type), intent(in) :: self
        real(rp), intent(in) :: eigval_pairs(:)
        real(rp), intent(out) :: trial_vectors(:, :)

        integer(ip) :: ivec, min_idx
        real(rp), allocatable :: remaining_pairs(:), unit_vector(:)

        ! a vanishing vector tells the solver that no direction is contributed for that
        ! slot, which is what is returned for every slot left unfilled below
        trial_vectors = 0.0_rp

        ! fill the requested slots with the rotations belonging to the most negative
        ! remaining eigenvalue pairs, stopping as soon as none is negative any more
        allocate(remaining_pairs, source=eigval_pairs)
        allocate(unit_vector(size(eigval_pairs)))
        do ivec = 1, size(trial_vectors, 2, kind=ip)
            min_idx = minloc(remaining_pairs, dim=1)
            if (remaining_pairs(min_idx) >= 0.0_rp) exit
            unit_vector = 0.0_rp
            unit_vector(min_idx) = 1.0_rp
            trial_vectors(:, ivec) = self%rotate_from_hess_eigenbasis(unit_vector)
            remaining_pairs(min_idx) = huge(1.0_rp)
        end do

    end subroutine fill_extra_trial_vectors_orbital_basis

    subroutine compute_sqrt_and_inv_sqrt(A, sqrtA, inv_sqrtA, settings, error)
        !
        ! this subroutine calculates the square root and inverse square root of a
        ! symmetric positive definite matrix from its eigendecomposition, with
        ! LAPACK's divide-and-conquer solver, whose eigenvector computation, unlike
        ! that of the QR algorithm, is built on threaded level 3 BLAS, and returns an
        ! error for a matrix which is not positive definite
        !
        use opentrustregion_core, only: verbosity_error

        real(rp), intent(in) :: A(:, :)
        real(rp), allocatable, intent(out) :: sqrtA(:, :), inv_sqrtA(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error

        integer(ip) :: n, lwork, liwork, info, iwork_query(1), i
        real(rp) :: work_query(1)
        real(rp), allocatable :: eigvecs(:, :), eigvals(:), scaled(:, :), work(:)
        integer(ip), allocatable :: iwork(:)
        character(len=300) :: msg
        external :: dsyevd, dgemm

        ! initialize error flag
        error = 0

        ! get matrix dimension
        n = size(A, 1)

        ! allocate eigenvector and eigenvalue arrays
        allocate(eigvecs(n, n), eigvals(n))

        ! copy input because dsyevd overwrites it
        eigvecs = A

        ! query optimal workspace sizes
        call dsyevd("V", "U", n, eigvecs, n, eigvals, work_query, -1_ip, iwork_query, &
                    -1_ip, info)
        lwork = int(work_query(1), kind=ip)
        liwork = iwork_query(1)
        allocate(work(lwork), iwork(liwork))

        ! perform eigendecomposition
        call dsyevd("V", "U", n, eigvecs, n, eigvals, work, lwork, iwork, liwork, info)

        ! deallocate work arrays
        deallocate(work, iwork)

        ! check for successful execution
        if (info /= 0) then
            write(msg, '(A, I0)') "Eigendecomposition failed: Error in DSYEVD, "// &
                "info = ", info
            call settings%log(msg, verbosity_error, .true.)
            error = 1
            return
        end if

        ! the square roots exist only for a positive definite matrix
        if (.not. all(eigvals > 0.0_rp)) then
            call settings%log("Square root of a matrix which is not positive "// &
                              "definite requested.", verbosity_error, .true.)
            error = 1
            return
        end if

        ! get square roots of eigenvalues
        eigvals = sqrt(eigvals)

        ! construct the square root V diag(sqrt(lambda)) V^T and the inverse square
        ! root V diag(1 / sqrt(lambda)) V^T of A from the scaled eigenvectors
        allocate(sqrtA(n, n), inv_sqrtA(n, n), scaled(n, n))
        do i = 1, n
            scaled(:, i) = eigvals(i) * eigvecs(:, i)
        end do
        call dgemm("N", "T", n, n, n, 1.0_rp, scaled, n, eigvecs, n, 0.0_rp, sqrtA, n)
        do i = 1, n
            scaled(:, i) = eigvecs(:, i) / eigvals(i)
        end do
        call dgemm("N", "T", n, n, n, 1.0_rp, scaled, n, eigvecs, n, 0.0_rp, &
                   inv_sqrtA, n)

    end subroutine compute_sqrt_and_inv_sqrt

    subroutine compute_inv_sqrt_near_identity(A, inv_sqrtA, settings, error)
        !
        ! this subroutine calculates the inverse square root of a symmetric positive
        ! definite matrix that is the identity up to a perturbation E = A - I, such as
        ! the overlap matrix of orthonormal orbitals after a rotation, from the
        ! first-order series I - E / 2, whose remainder of about 3 ||E||^2 / 8 is below
        ! rounding for the Frobenius norms the series is used for, and from the
        ! eigendecomposition of A otherwise
        !
        real(rp), intent(in) :: A(:, :)
        real(rp), allocatable, intent(out) :: inv_sqrtA(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error

        ! largest Frobenius norm of the perturbation for which the series is used
        real(rp), parameter :: series_max_norm = 1e-8_rp

        integer(ip) :: n, i
        real(rp), allocatable :: e(:, :), sqrtA(:, :)
        real(rp), external :: dnrm2

        ! initialize error flag
        error = 0

        ! get matrix dimension
        n = size(A, 1)

        ! perturbation from the identity
        allocate(e, source=A)
        do i = 1, n
            e(i, i) = e(i, i) - 1.0_rp
        end do

        ! fall back to the eigendecomposition for a larger perturbation
        if (.not. dnrm2(n * n, e, 1_ip) <= series_max_norm) then
            call compute_sqrt_and_inv_sqrt(A, sqrtA, inv_sqrtA, settings, error)
            return
        end if

        ! sum the series I - E / 2
        inv_sqrtA = -0.5_rp * e
        do i = 1, n
            inv_sqrtA(i, i) = inv_sqrtA(i, i) + 1.0_rp
        end do

    end subroutine compute_inv_sqrt_near_identity

    function matrix_exponential(A, settings, error) result(expA)
        !
        ! this function calculates the matrix exponential of a real antisymmetric or
        ! symmetric matrix using the scaling and squaring method applied to the Taylor
        ! expansion of the exponential, the scale factor is derived from the Frobenius
        ! norm which is an upper bound for the spectral norm, convergence is tested
        ! against the last term of the expansion which works because the sum of the
        ! Frobenius norms of two matrices is larger than the Frobenius norm of the sum
        ! of both matrices; the scaling bounds the norm of the scaled matrix by 1/8, so
        ! that the terms fall below the threshold after about ten orders, while a
        ! matrix whose norm is not finite, for which no scale factor exists, is refused
        !
        use opentrustregion_core, only: verbosity_error
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        real(rp), intent(in) :: A(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error
        real(rp), allocatable :: expA(:, :)

        integer(ip) :: n, i, power
        real(rp) :: scale, fac, A_norm
        real(rp), allocatable :: An(:, :), tmp(:, :)
        real(rp), external :: dnrm2
        external :: dgemm

        ! initialize error flag
        error = 0

        ! matrix size
        n = size(A, 1)

        ! workspace allocation
        allocate(An(n, n), tmp(n, n), expA(n, n))

        ! compute Frobenius norm of A, which has to be finite
        A_norm = dnrm2(size(A, kind=ip), A, 1_ip)
        if (.not. ieee_is_finite(A_norm)) then
            call settings%log("Matrix exponential of a matrix whose norm is not "// &
                              "finite requested.", verbosity_error, .true.)
            error = 1
            return
        end if

        ! determine scale factor
        power = 3
        if (A_norm > 1.0_rp) then
            power = power + int(ceiling(log(A_norm) / log(2.0_rp)))
        end if
        scale = 2.0_rp**(-power)

        ! initialize exponential and product of matrices
        expA = 0.0_rp
        An = 0.0_rp
        do i = 1, n
            expA(i, i) = 1.0_rp
            An(i, i) = 1.0_rp
        end do

        ! perform Taylor expansion
        i = 1
        fac = 1.0_rp
        do while (A_norm > 1e-12_rp)
            ! get factorial
            fac = fac / real(i, kind=rp)

            ! multiply another matrix and change scale factor accordingly
            call dgemm("N", "N", n, n, n, scale, A, n, An, n, 0.0_rp, tmp, n)
            An = tmp

            ! add next expansion order
            expA = expA + fac * An

            ! convergence check for last expansion order
            A_norm = fac * dnrm2(size(An, kind=ip), An, 1_ip)

            ! next expansion order
            i = i + 1
        end do
        deallocate(An)

        ! squaring step
        do i = 1, power
            call dgemm("N", "N", n, n, n, 1.0_rp, expA, n, expA, n, 0.0_rp, tmp, n)
            expA = tmp
        end do

    end function matrix_exponential

    function orbital_energy_scale(n_particle) result(shell_scale)
        !
        ! this function returns the factor between orbital energy differences and the
        ! eigenvalues of the static part of the Hessian for a closed-shell (one
        ! particle channel) or an open-shell system (two particle channels)
        !
        integer(ip), intent(in) :: n_particle
        real(rp) :: shell_scale

        ! set the factor of a closed- or an open-shell system
        shell_scale = merge(4.0_rp, 2.0_rp, n_particle == 1)

    end function orbital_energy_scale

    function positive_definite_divisors(eigval_pairs, n_particle) result(divisors)
        !
        ! this function returns the divisors of a positive-definite preconditioner
        ! acting in the eigenbasis of the static part of the Hessian: the magnitudes of
        ! its eigenvalues, floored at the eigenvalue of the smallest orbital energy
        ! difference
        !
        real(rp), intent(in) :: eigval_pairs(:)
        integer(ip), intent(in) :: n_particle
        real(rp) :: divisors(size(eigval_pairs))

        ! take magnitudes and floor small divisors
        divisors = max(abs(eigval_pairs), &
                       orbital_energy_scale(n_particle) * min_orbital_energy_diff)

    end function positive_definite_divisors

    function channel_rows(lengths) result(rows)
        !
        ! this function returns the first and last row of every particle channel in a
        ! column which stacks the contributions of the channels, of the given lengths,
        ! one after another
        !
        integer(ip), intent(in) :: lengths(:)
        integer(ip) :: rows(2, size(lengths))

        integer(ip) :: i, offset

        ! stack the channels one after another
        offset = 0
        do i = 1, size(lengths, kind=ip)
            rows(1, i) = offset + 1
            rows(2, i) = offset + lengths(i)
            offset = rows(2, i)
        end do

    end function channel_rows

end module otr_common
