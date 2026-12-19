! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_common_unit_tests

    use opentrustregion_core, only: rp, ip, stderr
    use test_reference, only: tol, is_close, is_at_most
    use otr_common, only: extension_type, orbital_basis_type
    use, intrinsic :: iso_c_binding, only: c_bool

    implicit none

    ! names of the levels of an extension object, that of the solver and that of its
    ! stability check
    character(len=15), parameter :: level_names(2) = &
        [character(len=15) :: "solver", "stability check"]

    ! optional outputs requested on every call to the mock density matrix evaluating
    ! functions since the last reset, as bits in the order of their argument lists, so
    ! that tests can check that a routine only asks for what it needs; their number
    ! lets the mocks produce potential matrices which change between calls and thereby
    ! distinguish a cached quantity from one that was incorrectly recomputed from an
    ! unchanged input
    integer(ip), allocatable :: mock_requests(:)

    ! sum of the density matrix passed in the latest call to the mock density matrix
    ! evaluating functions, so that tests can check which density matrix is evaluated
    real(rp) :: mock_dm_sum

    ! multiplier of the density matrix returned by the mock density matrix evaluating
    ! functions, which differs between the first and any subsequent call, further
    ! multipliers for extension-specific potentials follow the same convention
    real(rp), parameter :: mock_fock_factor(2) = [2.0_rp, 5.0_rp]

    ! multiplier of the density matrix returned by the mock response functions
    real(rp), parameter :: mock_response_factor = 2.0_rp

    ! factor of the density matrix in the Fock matrix of the quadratic model energy of
    ! the closed-shell and the open-shell case, which is also its response
    real(rp), parameter :: model_response_scale(2) = [1.0_rp, 0.5_rp]

    ! multiple of the density matrix displacements of the other particle channels in
    ! the response of every channel of the open-shell response function which couples
    ! the channels
    real(rp), parameter :: mock_response_coupling = 0.5_rp

    ! mock extension for testing the routines which dispatch to an extension object:
    ! its roles record their name and the context they received and return what the
    ! shared mocks of the host's callback functions return, computed here, since these
    ! record a call of the host, with the error code the test sets, and the orbital
    ! update returns no Hessian linear transformation if the test disables it
    type, extends(extension_type) :: mock_extension_type
        character(len=40) :: called_role = ""
        class(*), pointer :: role_context => null()
        logical :: return_hess_x = .true.
        integer(ip) :: mock_error = 0
    contains
        procedure :: update_orbs => update_orbs_mock_extension
        procedure :: obj_func => obj_func_mock_extension
        procedure :: hess_x => hess_x_mock_extension
        procedure :: precond => precond_mock_extension
        procedure :: precond_pd => precond_pd_mock_extension
        procedure :: project => project_mock_extension
        procedure :: get_extra_trial_vectors => get_extra_trial_vectors_mock_extension
    end type

    ! identifiers of the owned mock extension objects freed so far, which their
    ! finalizer records, so that tests can check which objects were freed
    integer(ip), allocatable :: freed_extension_ids(:)

    ! mock extension object for testing the ownership of extension objects by solver
    ! settings, whose finalizer records its identifier when it is freed
    type, extends(extension_type) :: owned_mock_extension_type
        integer(ip) :: id = 0
    contains
        final :: finalize_owned_mock_extension
    end type

    ! mock orbital basis for testing the operations every orbital basis shares, such as
    ! the preconditioners: it rotates vectors into and out of the eigenbasis of the
    ! static part of the Hessian with a fixed orthogonal matrix and returns cached
    ! eigenvalue pairs, which refreshing the eigendecomposition overwrites with those
    ! of the current static part; its orbital updating operations do nothing
    type, extends(orbital_basis_type) :: mock_orbital_basis_type
        real(rp), allocatable :: eigvecs(:, :), eigval_pairs(:), static_eigval_pairs(:)
    contains
        procedure :: update_orbs => mock_basis_update_orbs
        procedure :: hess_x => mock_basis_hess_x
        procedure :: rotate_orbitals => mock_rotate_orbitals
        procedure :: calculate_grad_h_diag => mock_calculate_grad_h_diag
        procedure :: refresh_hess_eigen => mock_refresh_hess_eigen
        procedure :: rotate_to_hess_eigenbasis => mock_rotate_to_hess_eigenbasis
        procedure :: rotate_from_hess_eigenbasis => mock_rotate_from_hess_eigenbasis
        procedure :: get_hess_eigval_pairs => mock_get_hess_eigval_pairs
    end type

contains

    subroutine mock_host_update_orbs_no_hess_x(kappa, func, grad, h_diag, &
                                               hess_x_funptr, error, context)
        !
        ! this subroutine is a mock host orbital update function which returns no
        ! Hessian linear transformation
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common_mock, only: mock_update_orbs

        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call mock_update_orbs(kappa, func, grad, h_diag, hess_x_funptr, error, context)
        hess_x_funptr => null()

    end subroutine mock_host_update_orbs_no_hess_x

    subroutine mock_host_stability_precond(residual, mu, precond_residual, error, &
                                           context)
        !
        ! this subroutine is a mock host level-shifted preconditioner of the stability
        ! check, which behaves like the solver's but is a different function
        !
        use otr_common_mock, only: mock_precond, host_called

        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call mock_precond(residual, mu, precond_residual, error, context)
        host_called = "stability_precond"

    end subroutine mock_host_stability_precond

    subroutine mock_host_project(vector, error, context)
        !
        ! this subroutine is a mock host projection of the solver
        !
        use otr_common_mock, only: record_host_call

        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = record_host_call("project", context)
        vector = 2.0_rp * vector

    end subroutine mock_host_project

    subroutine mock_host_stability_project(vector, error, context)
        !
        ! this subroutine is a mock host projection of the stability check, which
        ! behaves like the solver's but is a different function
        !
        use otr_common_mock, only: host_called

        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call mock_host_project(vector, error, context)
        host_called = "stability_project"

    end subroutine mock_host_stability_project

    subroutine mock_host_stability_get_extra_trial_vectors(trial_vectors, error, &
                                                           context)
        !
        ! this subroutine is a mock host extra trial vector function of the stability
        ! check, which behaves like the solver's but is a different function
        !
        use otr_common_mock, only: mock_get_extra_trial_vectors, host_called

        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call mock_get_extra_trial_vectors(trial_vectors, error, context)
        host_called = "stability_get_extra_trial_vectors"

    end subroutine mock_host_stability_get_extra_trial_vectors

    function mock_host_conv_check(error, context) result(converged)
        !
        ! this function is a mock host convergence check of the solver
        !
        use otr_common_mock, only: record_host_call

        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        logical :: converged

        error = record_host_call("conv_check", context)
        converged = .true.

    end function mock_host_conv_check

    function mock_host_stability_conv_check(error, context) result(converged)
        !
        ! this function is a mock host convergence check of the stability check, which
        ! behaves like the solver's but is a different function
        !
        use otr_common_mock, only: record_host_call

        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        logical :: converged

        error = record_host_call("stability_conv_check", context)
        converged = .true.

    end function mock_host_stability_conv_check

    subroutine mock_host_stability_hess_x(x, hess_x, error, context)
        !
        ! this subroutine is a mock host Hessian linear transformation of the stability
        ! check, which behaves like the solver's but is a different function
        !
        use otr_common_mock, only: mock_hess_x, host_called

        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call mock_hess_x(x, hess_x, error, context)
        host_called = "stability_hess_x"

    end subroutine mock_host_stability_hess_x

    subroutine mock_host_logger(message, context)
        !
        ! this subroutine is a mock host logging function of the solver, which appends
        ! the message to the log of the test context
        !
        use opentrustregion_unit_tests, only: logger
        use otr_common_mock, only: host_called

        character(len=*), intent(in) :: message
        class(*), intent(in), pointer :: context

        call logger(message, context)
        host_called = "logger"

    end subroutine mock_host_logger

    subroutine mock_host_stability_logger(message, context)
        !
        ! this subroutine is a mock host logging function of the stability check, which
        ! behaves like the solver's but is a different function
        !
        use otr_common_mock, only: host_called

        character(len=*), intent(in) :: message
        class(*), intent(in), pointer :: context

        call mock_host_logger(message, context)
        host_called = "stability_logger"

    end subroutine mock_host_stability_logger

    subroutine update_orbs_mock_extension(self, kappa, func, grad, h_diag, &
                                          hess_x_funptr, error, context)
        !
        ! this subroutine is the orbital update of the mock extension, which records
        ! its call and context and returns what the shared mock returns
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common_mock, only: mock_hess_x

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        self%called_role = "update_orbs"
        self%role_context => context
        func = sum(kappa)
        grad = 2.0_rp * kappa
        h_diag = 3.0_rp * kappa
        hess_x_funptr => mock_hess_x
        if (.not. self%return_hess_x) hess_x_funptr => null()
        error = self%mock_error

    end subroutine update_orbs_mock_extension

    subroutine hess_x_mock_extension(self, x, hess_x, error, context)
        !
        ! this subroutine is the Hessian linear transformation of the mock extension,
        ! which records its call and context and returns what the shared mock returns
        !

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        self%called_role = "hess_x"
        self%role_context => context
        hess_x = 4.0_rp * x
        error = self%mock_error

    end subroutine hess_x_mock_extension

    function obj_func_mock_extension(self, kappa, error, context) result(func)
        !
        ! this function is the objective function of the mock extension, which records
        ! its call and context and returns what the shared mock returns
        !

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: func

        self%called_role = "obj_func"
        self%role_context => context
        func = sum(kappa)
        error = self%mock_error

    end function obj_func_mock_extension

    subroutine precond_mock_extension(self, residual, mu, precond_residual, error, &
                                      context)
        !
        ! this subroutine is the level-shifted preconditioner of the mock extension,
        ! which records its call and context and returns what the shared mock returns
        !

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        self%called_role = "precond"
        self%role_context => context
        precond_residual = mu * residual
        error = self%mock_error

    end subroutine precond_mock_extension

    subroutine precond_pd_mock_extension(self, residual, precond_residual, error, &
                                         context)
        !
        ! this subroutine is the positive-definite preconditioner of the mock
        ! extension, which records its call and context and returns the results of the
        ! shared mock
        !

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        self%called_role = "precond_pd"
        self%role_context => context
        precond_residual = 3.0_rp * residual
        error = self%mock_error

    end subroutine precond_pd_mock_extension

    subroutine project_mock_extension(self, vector, error, context)
        !
        ! this subroutine is the projection of the mock extension, which records its
        ! call and context and doubles the vector
        !
        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        self%called_role = "project"
        self%role_context => context
        vector = 2.0_rp * vector
        error = self%mock_error

    end subroutine project_mock_extension

    subroutine get_extra_trial_vectors_mock_extension(self, trial_vectors, error, &
                                                      context)
        !
        ! this subroutine is the extra trial vector function of the mock extension,
        ! which records its call and context and returns what the shared mock returns
        !

        class(mock_extension_type), intent(inout) :: self
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: i

        self%called_role = "get_extra_trial_vectors"
        self%role_context => context
        do i = 1, size(trial_vectors, 2)
            trial_vectors(:, i) = real(i, kind=rp)
        end do
        error = self%mock_error

    end subroutine get_extra_trial_vectors_mock_extension

    subroutine finalize_owned_mock_extension(self)
        !
        ! this subroutine records the identifier of an owned mock extension object when
        ! it is freed
        !
        type(owned_mock_extension_type), intent(inout) :: self

        if (.not. allocated(freed_extension_ids)) allocate(freed_extension_ids(0))
        freed_extension_ids = [freed_extension_ids, self%id]

    end subroutine finalize_owned_mock_extension

    function mock_factor(factors) result(factor)
        !
        ! this function returns the multiplier the mock density matrix evaluating
        ! functions apply on the current call
        !
        real(rp), intent(in) :: factors(:)
        real(rp) :: factor

        factor = factors(min(size(mock_requests), size(factors)))

    end function mock_factor

    subroutine record_mock_call(request)
        !
        ! this subroutine records a call to a mock density matrix evaluating function
        ! together with the optional outputs it was asked for
        !
        integer(ip), intent(in) :: request

        if (allocated(mock_requests)) then
            mock_requests = [mock_requests, request]
        else
            mock_requests = [request]
        end if

    end subroutine record_mock_call

    subroutine mock_get_response_cs(dm, response, error, context)
        !
        ! this subroutine is a mock response function for the closed-shell case
        !
        use otr_common_mock, only: record_host_call, inject_host_nan

        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out), target, contiguous :: response(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! check host context and fail with the error code set in it or return a value
        ! that is not a number
        error = record_host_call("get_response", context)
        response = mock_response_factor * dm
        call inject_host_nan(context, 1_ip, response(1, 1))

    end subroutine mock_get_response_cs

    subroutine mock_get_response_os(dm, response, error, context)
        !
        ! this subroutine is a mock response function for the open-shell case
        !
        use otr_common_mock, only: record_host_call, inject_host_nan

        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out), target :: response(:, :, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! check host context and fail with the error code set in it or return a value
        ! that is not a number
        error = record_host_call("get_response", context)
        response = mock_response_factor * dm
        call inject_host_nan(context, 1_ip, response(1, 1, 1))

    end subroutine mock_get_response_os

    subroutine mock_get_stale_response_os(dm, response, error, context)
        !
        ! this subroutine is a mock response function for the open-shell case which
        ! belongs to outdated orbitals and returns a vanishing response
        !
        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out), target :: response(:, :, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = 0
        response = 0.0_rp * dm

    end subroutine mock_get_stale_response_os

    subroutine model_response_cs(dm, response, error, context)
        !
        ! this subroutine is the response function of the closed-shell quadratic model
        ! energy
        !
        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out), target, contiguous :: response(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = 0
        response = model_response_scale(1) * dm

    end subroutine model_response_cs

    subroutine model_response_os(dm, response, error, context)
        !
        ! this subroutine is the response function of the open-shell quadratic model
        ! energy
        !
        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out), target :: response(:, :, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = 0
        response = model_response_scale(2) * dm

    end subroutine model_response_os

    subroutine mock_get_coupled_response_os(dm, response, error, context)
        !
        ! this subroutine is a mock response function for the open-shell case which
        ! couples the particle channels, as the Coulomb response does: the response of
        ! every channel is the multiple of the mock response function of its own
        ! density matrix displacement plus a multiple of those of the other channels
        !
        use otr_common_mock, only: record_host_call, inject_host_nan

        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out), target :: response(:, :, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: k

        ! check host context and fail with the error code set in it
        error = record_host_call("get_response", context)
        do k = 1, size(dm, 3, kind=ip)
            response(:, :, k) = mock_response_factor * dm(:, :, k) + &
                                mock_response_coupling * (sum(dm, dim=3) - dm(:, :, k))
        end do
        call inject_host_nan(context, 1_ip, response(1, 1, 1))

    end subroutine mock_get_coupled_response_os

    subroutine mock_evaluate_dm_cs(dm, energy, fock, get_response_funptr, error, &
                                   context)
        !
        ! this subroutine is a mock density matrix evaluating function for the
        ! closed-shell case, which returns a multiple of the density matrix that
        ! changes between calls so that non-vanishing differences are produced
        !
        use otr_common, only: get_response_cs_type
        use otr_common_mock, only: record_host_call, inject_host_nan

        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out) :: energy
        real(rp), intent(out), optional, target, contiguous :: fock(:, :)
        procedure(get_response_cs_type), intent(out), optional, pointer :: &
            get_response_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! check host context and fail with the error code set in it
        error = record_host_call("evaluate_dm", context)
        if (error /= 0) then
            energy = sum(dm)
            if (present(fock)) fock = 0.0_rp
            if (present(get_response_funptr)) get_response_funptr => null()
            return
        end if

        call record_mock_call(merge(1_ip, 0_ip, present(fock)) + &
                              merge(2_ip, 0_ip, present(get_response_funptr)))

        mock_dm_sum = sum(dm)
        energy = sum(dm)
        if (present(fock)) fock = mock_factor(mock_fock_factor) * dm
        if (present(get_response_funptr)) get_response_funptr => mock_get_response_cs

        ! return a value that is not a number in the energy or the Fock matrix if the
        ! host context asks for it
        call inject_host_nan(context, 1_ip, energy)
        if (present(fock)) call inject_host_nan(context, 2_ip, fock(1, 1))

    end subroutine mock_evaluate_dm_cs

    subroutine mock_evaluate_dm_os(dm, energy, fock, get_response_funptr, error, &
                                   context)
        !
        ! this subroutine is a mock density matrix evaluating function for the
        ! open-shell case, which returns a multiple of the density matrix that changes
        ! between calls so that non-vanishing differences are produced
        !
        use otr_common, only: get_response_os_type
        use otr_common_mock, only: record_host_call, inject_host_nan

        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out) :: energy
        real(rp), intent(out), optional, target :: fock(:, :, :)
        procedure(get_response_os_type), intent(out), optional, pointer :: &
            get_response_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        ! check host context and fail with the error code set in it
        error = record_host_call("evaluate_dm", context)
        if (error /= 0) then
            energy = sum(dm)
            if (present(fock)) fock = 0.0_rp
            if (present(get_response_funptr)) get_response_funptr => null()
            return
        end if

        call record_mock_call(merge(1_ip, 0_ip, present(fock)) + &
                              merge(2_ip, 0_ip, present(get_response_funptr)))

        mock_dm_sum = sum(dm)
        energy = sum(dm)
        if (present(fock)) fock = mock_factor(mock_fock_factor) * dm
        if (present(get_response_funptr)) get_response_funptr => mock_get_response_os

        ! return a value that is not a number in the energy or the Fock matrix if the
        ! host context asks for it
        call inject_host_nan(context, 1_ip, energy)
        if (present(fock)) call inject_host_nan(context, 2_ip, fock(1, 1, 1))

    end subroutine mock_evaluate_dm_os

    subroutine mock_evaluate_dm_no_response_cs(dm, energy, fock, get_response_funptr, &
                                               error, context)
        !
        ! this subroutine is a mock density matrix evaluating function for the
        ! closed-shell case which returns the energy and a Fock matrix but a requested
        ! response function disassociated, as the wrapper of a C or Python host that
        ! provides none does
        !
        use otr_common, only: get_response_cs_type

        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out) :: energy
        real(rp), intent(out), optional, target, contiguous :: fock(:, :)
        procedure(get_response_cs_type), intent(out), optional, pointer :: &
            get_response_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = 0
        energy = sum(dm)
        if (present(fock)) fock = mock_factor(mock_fock_factor) * dm
        if (present(get_response_funptr)) get_response_funptr => null()

    end subroutine mock_evaluate_dm_no_response_cs

    subroutine mock_evaluate_dm_no_response_os(dm, energy, fock, get_response_funptr, &
                                               error, context)
        !
        ! this subroutine is a mock density matrix evaluating function for the
        ! open-shell case which returns the energy and a Fock matrix but a requested
        ! response function disassociated, as the wrapper of a C or Python host that
        ! provides none does
        !
        use otr_common, only: get_response_os_type

        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out) :: energy
        real(rp), intent(out), optional, target :: fock(:, :, :)
        procedure(get_response_os_type), intent(out), optional, pointer :: &
            get_response_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        error = 0
        energy = sum(dm)
        if (present(fock)) fock = mock_factor(mock_fock_factor) * dm
        if (present(get_response_funptr)) get_response_funptr => null()

    end subroutine mock_evaluate_dm_no_response_os

    subroutine mock_basis_update_orbs(self, kappa, func, grad, h_diag, hess_x_funptr, &
                                      error, context)
        !
        ! this subroutine is a mock of the orbital update of an orbital basis, which
        ! updates nothing
        !
        use opentrustregion_core, only: hess_x_type

        class(mock_orbital_basis_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        func = sum(kappa)
        grad = 0.0_rp
        h_diag = 0.0_rp
        hess_x_funptr => null()
        error = 0

    end subroutine mock_basis_update_orbs

    subroutine mock_basis_hess_x(self, x, hess_x, error, context)
        !
        ! this subroutine is a mock of the Hessian linear transformation of an orbital
        ! basis, which returns the trial vector
        !
        class(mock_orbital_basis_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        hess_x = x
        error = 0

    end subroutine mock_basis_hess_x

    subroutine mock_rotate_orbitals(self, kappa, error)
        !
        ! this subroutine is a mock of moving the orbitals, which does nothing
        !
        class(mock_orbital_basis_type), intent(inout) :: self
        real(rp), intent(in) :: kappa(:)
        integer(ip), intent(out) :: error

        error = 0

    end subroutine mock_rotate_orbitals

    subroutine mock_calculate_grad_h_diag(self, fock)
        !
        ! this subroutine is a mock of calculating the gradient and Hessian diagonal,
        ! which does nothing
        !
        class(mock_orbital_basis_type), intent(inout) :: self
        real(rp), intent(in) :: fock(:, :, :)

    end subroutine mock_calculate_grad_h_diag

    subroutine mock_refresh_hess_eigen(self, error)
        !
        ! this subroutine is a mock of refreshing the eigendecomposition of the static
        ! part of the Hessian, which takes over the eigenvalue pairs of the current
        ! static part if the cached ones are stale
        !
        class(mock_orbital_basis_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        error = 0
        if (.not. self%hess_eigen_stale) return
        self%eigval_pairs = self%static_eigval_pairs
        self%hess_eigen_stale = .false.

    end subroutine mock_refresh_hess_eigen

    function mock_rotate_to_hess_eigenbasis(self, vector) result(rotated)
        !
        ! this function is a mock of rotating a vector into the eigenbasis of the
        ! static part of the Hessian with the eigenvector matrix
        !
        class(mock_orbital_basis_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        rotated = matmul(transpose(self%eigvecs), vector)

    end function mock_rotate_to_hess_eigenbasis

    function mock_rotate_from_hess_eigenbasis(self, vector) result(rotated)
        !
        ! this function is a mock of rotating a vector out of the eigenbasis of the
        ! static part of the Hessian with the eigenvector matrix
        !
        class(mock_orbital_basis_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        rotated = matmul(self%eigvecs, vector)

    end function mock_rotate_from_hess_eigenbasis

    function mock_get_hess_eigval_pairs(self) result(eigval_pairs)
        !
        ! this function is a mock of returning the cached eigenvalue pairs of the
        ! static part of the Hessian
        !
        class(mock_orbital_basis_type), intent(in) :: self
        real(rp), allocatable :: eigval_pairs(:)

        eigval_pairs = self%eigval_pairs

    end function mock_get_hess_eigval_pairs

    function diagonal_matrix(values) result(matrix)
        !
        ! this function returns the diagonal matrix of the given values
        !
        real(rp), intent(in) :: values(:)
        real(rp) :: matrix(size(values), size(values))

        integer(ip) :: i

        matrix = 0.0_rp
        do i = 1, size(values, kind=ip)
            matrix(i, i) = values(i)
        end do

    end function diagonal_matrix

    function generate_random_orthogonal_matrix(n) result(matrix)
        !
        ! this function returns a random orthogonal matrix, obtained as the
        ! eigenvectors of a random symmetric matrix
        !
        use opentrustregion_unit_tests, only: generate_random_symm_matrix

        integer(ip), intent(in) :: n
        real(rp) :: matrix(n, n)

        integer(ip) :: lwork, info
        real(rp) :: eigvals(n)
        real(rp), allocatable :: work(:)
        external :: dsyev

        matrix = generate_random_symm_matrix(n)
        allocate(work(1))
        call dsyev("V", "U", n, matrix, n, eigvals, work, -1_ip, info)
        lwork = int(work(1))
        deallocate(work)
        allocate(work(lwork))
        call dsyev("V", "U", n, matrix, n, eigvals, work, lwork, info)
        deallocate(work)

    end function generate_random_orthogonal_matrix

    function generate_random_density_matrix(n, n_occ) result(dm)
        !
        ! this function generates a random valid density matrix by first generating a
        ! random set of orthonormal basis vectors and then summing the outer products
        ! of these
        !
        use opentrustregion_core, only: numerical_zero

        integer(ip), intent(in) :: n, n_occ
        real(rp) :: dm(n, n)

        real(rp) :: vec(n), val, u(n, n_occ)
        integer(ip) :: i, j

        ! generate random orthonormal basis
        do j = 1, n_occ
            do
                call random_number(vec)
                do i = 1, j - 1
                    vec = vec - sum(vec * u(:, i)) * u(:, i)
                end do
                val = sqrt(sum(vec**2))
                if (val >= numerical_zero) then
                    u(:, j) = vec / val
                    exit
                end if
            end do
        end do

        ! construct valid density matrix by summing outer products of basis vectors
        dm = matmul(u, transpose(u))

    end function generate_random_density_matrix

    subroutine setup_mock_extension(extension, context, stability_context)
        !
        ! this subroutine sets up a mock extension whose levels hold every mock host
        ! callback function, those of the stability check where the stability check has
        ! its own, and the given host contexts, so that a callback function forwarding
        ! to the wrong level is detected by the context it passes, and arms these
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common_mock, only: mock_update_orbs, mock_obj_func, mock_hess_x, &
                                   mock_precond, mock_precond_pd, &
                                   mock_get_extra_trial_vectors, host_called
        use test_reference, only: reset_host_context, n_param

        type(mock_extension_type), intent(out), target :: extension
        type(test_context_type), intent(inout), target :: context, stability_context

        extension%n_param = n_param
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        associate (host => extension%solver_level%host)
            host%context => context
            host%update_orbs => mock_update_orbs
            host%obj_func => mock_obj_func
            host%hess_x => mock_hess_x
            host%precond => mock_precond
            host%precond_pd => mock_precond_pd
            host%project => mock_host_project
            host%get_extra_trial_vectors => mock_get_extra_trial_vectors
            host%conv_check => mock_host_conv_check
            host%stability_hess_x => mock_host_stability_hess_x
            host%logger => mock_host_logger
        end associate
        associate (host => extension%stability_level%host)
            host%context => stability_context
            host%update_orbs => mock_update_orbs
            host%obj_func => mock_obj_func
            host%hess_x => mock_hess_x
            host%precond => mock_host_stability_precond
            host%precond_pd => mock_precond_pd
            host%project => mock_host_stability_project
            host%get_extra_trial_vectors => mock_host_stability_get_extra_trial_vectors
            host%conv_check => mock_host_stability_conv_check
            host%stability_hess_x => mock_host_stability_hess_x
            host%logger => mock_host_stability_logger
        end associate

        ! clear the bookkeeping of the host contexts and arm them
        call reset_host_context()
        context%n_calls = 0
        context%mock_error = 0
        context%log_message = ""
        stability_context%n_calls = 0
        stability_context%mock_error = 0
        stability_context%log_message = ""
        host_called = ""

    end subroutine setup_mock_extension

    function level_context(extension, i_level) result(context)
        !
        ! this function returns the level of the solver (1) or of the stability check
        ! (2) of an extension object as the context a callback function receives, which
        ! production hands to the type-bound procedures of the object's roles
        !
        class(extension_type), intent(in), target :: extension
        integer(ip), intent(in) :: i_level
        class(*), pointer :: context

        if (i_level == 1) then
            context => extension%solver_level
        else
            context => extension%stability_level
        end if

    end function level_context

    subroutine setup_owned_mock_extension(object, id)
        !
        ! this subroutine sets up an owned mock extension object with the given
        ! identifier, whose level of the solver points back at it, as a factory sets up
        ! an object, and clears the record of freed objects
        !
        class(extension_type), allocatable, intent(out), target :: object
        integer(ip), intent(in) :: id

        allocate(owned_mock_extension_type :: object)
        select type (object)
        type is (owned_mock_extension_type)
            object%id = id
        end select
        object%solver_level%extension => object
        freed_extension_ids = [integer(ip) :: ]

    end subroutine setup_owned_mock_extension

    subroutine setup_owning_solver_settings(solver_settings, object)
        !
        ! this subroutine lets solver settings own an extension object as the wiring
        ! does, pointing the levels of the object back at it, making its level of the
        ! solver the context of the settings and moving it into the list of the objects
        ! they own
        !
        use otr_common, only: extension_solver_settings_type

        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        class(extension_type), allocatable, intent(inout), target :: object

        object%solver_level%extension => object
        object%stability_level%extension => object
        solver_settings%context => object%solver_level
        allocate(solver_settings%extensions(1))
        call move_alloc(object, solver_settings%extensions(1)%object)

    end subroutine setup_owning_solver_settings

    function wired_level(solver_settings) result(level)
        !
        ! this function returns the level of the solver of the extension object the
        ! solver settings own last if their context is this level, or a disassociated
        ! pointer otherwise
        !
        use otr_common, only: extension_solver_settings_type, extension_level_type

        type(extension_solver_settings_type), intent(in), target :: solver_settings
        type(extension_level_type), pointer :: level

        level => null()
        if (.not. allocated(solver_settings%extensions)) return
        level => solver_settings%extensions( &
            size(solver_settings%extensions))%object%solver_level
        if (.not. associated(solver_settings%context, level)) level => null()

    end function wired_level

    subroutine setup_mock_orbital_basis(basis, n_param)
        !
        ! this subroutine sets up a mock orbital basis with a random orthogonal
        ! eigenvector matrix and random eigenvalue pairs of the current static part of
        ! the Hessian, whose cached ones are those of an earlier static part and marked
        ! stale, so that a routine using them has to refresh them first
        !
        type(mock_orbital_basis_type), intent(out) :: basis
        integer(ip), intent(in) :: n_param

        basis%n_param = n_param
        basis%eigvecs = generate_random_orthogonal_matrix(n_param)
        allocate(basis%static_eigval_pairs(n_param))
        call random_number(basis%static_eigval_pairs)
        basis%static_eigval_pairs = 2.0_rp * basis%static_eigval_pairs - 1.0_rp
        allocate(basis%eigval_pairs(n_param), source=1.0_rp)
        basis%hess_eigen_stale = .true.

    end subroutine setup_mock_orbital_basis

    function ref_sr1_update(hess, steps, grad_diffs) result(updated)
        !
        ! this function returns the recursive SR1 updates of the symmetrized hess over
        ! the pairs of steps and gradient differences, skipping those whose denominator
        ! is too small

        !
        use otr_common, only: sr1_skip_thresh

        real(rp), intent(in) :: hess(:, :), steps(:, :), grad_diffs(:, :)
        real(rp) :: updated(size(hess, 1), size(hess, 2))

        real(rp) :: residual(size(steps, 1)), denominator
        integer(ip) :: n, j

        n = size(steps, 1, kind=ip)
        updated = 0.5_rp * (hess + transpose(hess))
        do j = 1, size(steps, 2, kind=ip)
            residual = grad_diffs(:, j) - matmul(updated, steps(:, j))
            denominator = dot_product(steps(:, j), residual)
            if (abs(denominator) <= &
                sr1_skip_thresh * norm2(steps(:, j)) * norm2(residual)) cycle
            updated = updated + &
                      spread(residual, 2, n) * spread(residual, 1, n) / denominator
        end do

    end function ref_sr1_update

    function ref_bfgs_update(hess, steps, grad_diffs) result(updated)
        !
        ! this function returns the recursive BFGS updates of the symmetrized hess over
        ! the pairs of steps and gradient differences, skipping those without
        ! sufficiently positive curvature in the pair or in the updated hess so far
        !
        use otr_common, only: bfgs_skip_thresh

        real(rp), intent(in) :: hess(:, :), steps(:, :), grad_diffs(:, :)
        real(rp) :: updated(size(hess, 1), size(hess, 2))

        real(rp) :: model_step(size(steps, 1)), curvature, model_curvature
        integer(ip) :: n, j

        n = size(steps, 1, kind=ip)
        updated = 0.5_rp * (hess + transpose(hess))
        do j = 1, size(steps, 2, kind=ip)
            curvature = dot_product(steps(:, j), grad_diffs(:, j))
            if (curvature <= &
                bfgs_skip_thresh * norm2(steps(:, j)) * norm2(grad_diffs(:, j))) cycle
            model_step = matmul(updated, steps(:, j))
            model_curvature = dot_product(steps(:, j), model_step)
            if (model_curvature <= &
                bfgs_skip_thresh * norm2(steps(:, j)) * norm2(model_step)) cycle
            updated = updated - spread(model_step, 2, n) * spread(model_step, 1, n) / &
                      model_curvature + spread(grad_diffs(:, j), 2, n) * &
                      spread(grad_diffs(:, j), 1, n) / curvature
        end do

    end function ref_bfgs_update

    logical function check_forwarded(test_name, i_level, host_callback, contexts, &
                                     case_name)
        !
        ! this function checks that a callback function called with the given level of
        ! an extension forwarded to the given mock host callback function with the host
        ! context of that level and not with that of the other level, naming the case
        ! instead of the level if one is given
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common_mock, only: host_called
        use test_reference, only: host_context_reached

        character(len=*), intent(in) :: test_name, host_callback
        integer(ip), intent(in) :: i_level
        type(test_context_type), intent(in) :: contexts(2)
        character(len=*), intent(in), optional :: case_name

        character(len=:), allocatable :: for_case

        ! assume tests pass
        check_forwarded = .true.

        ! name the case in the messages
        if (present(case_name)) then
            for_case = case_name
        else
            for_case = "the "//trim(level_names(i_level))
        end if

        if (host_called /= host_callback) then
            write(stderr, *) "test_"//test_name// &
                " failed: Forwarded to wrong host callback function for "//for_case//"."
            check_forwarded = .false.
        end if
        if (contexts(3 - i_level)%n_calls /= 0) then
            write(stderr, *) "test_"//test_name//" failed: Forwarded with host "// &
                "context of the other level for "//for_case//"."
            check_forwarded = .false.
        end if
        if (.not. host_context_reached(test_name, contexts(i_level))) &
            check_forwarded = .false.

    end function check_forwarded

    logical function check_role_called(test_name, extension, role, context, case_name)
        !
        ! this function checks that the given role of the mock extension was called,
        ! with the given context if one is given, naming the case if one is given
        !
        character(len=*), intent(in) :: test_name, role
        type(mock_extension_type), intent(in) :: extension
        class(*), intent(in), pointer, optional :: context
        character(len=*), intent(in), optional :: case_name

        character(len=:), allocatable :: for_case

        ! assume tests pass
        check_role_called = .true.

        ! name the case in the messages
        for_case = ""
        if (present(case_name)) for_case = " for "//case_name

        if (extension%called_role /= role) then
            write(stderr, *) "test_"//test_name//" failed: Role "//role// &
                " of the extension object not called"//for_case//"."
            check_role_called = .false.
        end if
        if (present(context)) then
            if (.not. associated(extension%role_context, context)) then
                write(stderr, *) "test_"//test_name//" failed: Role "//role//" of "// &
                    "the extension object called with the wrong context"//for_case//"."
                check_role_called = .false.
            end if
        end if

    end function check_role_called

    logical function check_mock_factory_logger(settings, defaults, test_name) &
        result(passed)
        !
        ! this function checks the logging function of the settings a mock factory
        ! received, which settings that were not initialized and are expected as the
        ! default settings do not carry and every other settings carry, and calls it
        ! with their host context
        !
        use opentrustregion_core, only: settings_type

        class(settings_type), intent(in) :: settings
        logical, intent(in) :: defaults
        character(len=*), intent(in) :: test_name

        passed = .true.
        if (defaults) then
            if (associated(settings%logger)) then
                passed = .false.
                write(stderr, *) test_name//" failed: Logging function passed for "// &
                    "settings that were not initialized."
            end if
        else if (.not. associated(settings%logger)) then
            passed = .false.
            write(stderr, *) test_name// &
                " failed: Passed logging function not associated with value."
        else
            call settings%logger("test", settings%context)
        end if

    end function check_mock_factory_logger

    logical function check_mock_factory_ao_overlap(ao_overlap, n_ao, test_name) &
        result(passed)
        !
        ! this function checks the shape and values of the AO overlap matrix and the
        ! number of AOs a mock factory of an orbital basis received, which the C
        ! wrapper hands over from the patterns of the shared test reference
        !
        use c_interface, only: c_ip
        use otr_common_test_reference, only: n_ao_ref => n_ao, ao_overlap_pattern

        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_ao
        character(len=*), intent(in) :: test_name

        passed = .true.
        if (any(shape(ao_overlap) /= [n_ao_ref, n_ao_ref])) then
            passed = .false.
            write(stderr, *) test_name// &
                " failed: Passed AO overlap matrix shaped wrong."
        else if (.not. all(is_close(ao_overlap, real( &
            ao_overlap_pattern(int(n_ao_ref, kind=c_ip)), kind=rp)))) then
            passed = .false.
            write(stderr, *) test_name//" failed: Passed AO overlap matrix wrong."
        end if
        if (n_ao /= n_ao_ref) then
            passed = .false.
            write(stderr, *) test_name//" failed: Passed number of AOs wrong."
        end if

    end function check_mock_factory_ao_overlap

    logical function check_invoke_evaluate_dm(test_name, i_shell) result(test_passed)
        !
        ! this function tests the subroutine which calls the density matrix evaluating
        ! function of an orbital basis of the closed-shell (i_shell = 1) or the
        ! open-shell case (i_shell = 2)
        !
        use otr_common, only: orbital_settings_type, evaluate_dm_cs_type, &
                              evaluate_dm_os_type, get_response_cs_type, &
                              get_response_os_type, invoke_evaluate_dm_cs, &
                              invoke_evaluate_dm_os, error_evaluate_dm
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use otr_common_test_reference, only: n_ao, shell_names
        use test_reference, only: arm_host_context, host_context_reached

        character(len=*), intent(in) :: test_name
        integer(ip), intent(in) :: i_shell

        integer(ip), parameter :: error_origin = 4200
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: context
        procedure(evaluate_dm_cs_type), pointer :: evaluate_dm_cs
        procedure(evaluate_dm_os_type), pointer :: evaluate_dm_os
        procedure(get_response_cs_type), pointer :: get_response_cs
        procedure(get_response_os_type), pointer :: get_response_os
        real(rp), target :: dm(n_ao, n_ao, i_shell), fock(n_ao, n_ao, i_shell)
        real(rp) :: energy
        integer(ip) :: error
        logical :: response_set
        character(len=:), allocatable :: suffix

        ! assume tests pass
        test_passed = .true.
        suffix = " for the "//trim(shell_names(i_shell))//" case."

        ! call a density matrix evaluating function with a random density matrix and
        ! check that it receives the density matrix and the host context and that its
        ! energy, Fock matrix and response function are returned
        call setup_settings(settings, context)
        call arm_host_context(settings, context)
        evaluate_dm_cs => mock_evaluate_dm_cs
        evaluate_dm_os => mock_evaluate_dm_os
        get_response_cs => null()
        get_response_os => null()
        call random_number(dm)
        mock_requests = [integer(ip) :: ]
        call evaluate()
        if (error /= 0) then
            write(stderr, *) "test_"//test_name//" failed: Produced error"//suffix
            test_passed = .false.
        end if
        if (.not. is_close(energy, sum(dm))) then
            write(stderr, *) "test_"//test_name//" failed: Energy not returned"//suffix
            test_passed = .false.
        end if
        if (.not. all(is_close(fock, mock_fock_factor(1) * dm))) then
            write(stderr, *) "test_"//test_name//" failed: Fock matrix not returned"// &
                suffix
            test_passed = .false.
        end if
        if (i_shell == 1) then
            response_set = associated(get_response_cs, mock_get_response_cs)
        else
            response_set = associated(get_response_os, mock_get_response_os)
        end if
        if (.not. response_set) then
            write(stderr, *) "test_"//test_name// &
                " failed: Response function not returned"//suffix
            test_passed = .false.
        end if
        if (.not. host_context_reached(test_name, context)) test_passed = .false.

        ! let the function fail and check that its error is passed on with its origin
        context%mock_error = 3
        call evaluate()
        if (error /= error_evaluate_dm + 3) then
            write(stderr, *) "test_"//test_name// &
                " failed: Error of the function not passed on with its origin"//suffix
            test_passed = .false.
        end if
        context%mock_error = 0

        ! let the function return a Fock matrix that is not finite at a finite energy,
        ! which has to be reported with the origin of the object and an error message
        call setup_error_logging(settings, context)
        context%nan_output = 2
        call evaluate()
        if (error /= error_origin + 1) then
            write(stderr, *) "test_"//test_name//" failed: Fock matrix that is not "// &
                "finite not reported with the origin of the object"//suffix
            test_passed = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_"//test_name//" failed: No error message "// &
                "printed for a Fock matrix that is not finite"//suffix
            test_passed = .false.
        end if

        ! let the function return an energy that is not a number, alone and together
        ! with a Fock matrix that is not a number, which has to be returned as a
        ! positive infinite value without an error, since an infinite energy rejects
        ! the point and leaves the Fock matrix unused
        context%nan_output = 1
        call evaluate()
        if (error /= 0 .or. .not. energy > huge(energy)) then
            write(stderr, *) "test_"//test_name//" failed: Energy that is not a "// &
                "number not returned as a positive infinite value without an error"// &
                suffix
            test_passed = .false.
        end if
        context%nan_output = -1
        call evaluate()
        if (error /= 0 .or. .not. energy > huge(energy)) then
            write(stderr, *) "test_"//test_name// &
                " failed: Fock matrix checked at an infinite energy"//suffix
            test_passed = .false.
        end if
        context%nan_output = 0

        ! let the function return no response function although one was requested,
        ! leaving the pointer associated with the response function of an earlier call,
        ! which has to be reported with the origin of the object and an error message
        evaluate_dm_cs => mock_evaluate_dm_no_response_cs
        evaluate_dm_os => mock_evaluate_dm_no_response_os
        get_response_cs => mock_get_response_cs
        get_response_os => mock_get_response_os
        context%log_message = ""
        call evaluate()
        if (error /= error_origin + 1) then
            write(stderr, *) "test_"//test_name//" failed: Missing response "// &
                "function not reported with the origin of the object"//suffix
            test_passed = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_"//test_name//" failed: No error message "// &
                "printed for a missing response function"//suffix
            test_passed = .false.
        end if

    contains

        subroutine evaluate()
            !
            ! this subroutine calls the routine under test for the case, asking for the
            ! Fock matrix and the response function
            !
            if (i_shell == 1) then
                call invoke_evaluate_dm_cs(evaluate_dm_cs, dm(:, :, 1), energy, &
                                           settings, error_origin, error, &
                                           fock(:, :, 1), get_response_cs)
            else
                call invoke_evaluate_dm_os(evaluate_dm_os, dm, energy, settings, &
                                           error_origin, error, fock, get_response_os)
            end if

        end subroutine evaluate

    end function check_invoke_evaluate_dm

    logical function check_invoke_get_response(test_name, i_shell) result(test_passed)
        !
        ! this function tests the subroutine which calls the response function of an
        ! orbital basis of the closed-shell (i_shell = 1) or the open-shell case
        ! (i_shell = 2)
        !
        use otr_common, only: orbital_settings_type, get_response_cs_type, &
                              get_response_os_type, invoke_get_response_cs, &
                              invoke_get_response_os, error_get_response
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use otr_common_test_reference, only: n_ao, shell_names
        use test_reference, only: arm_host_context, host_context_reached

        character(len=*), intent(in) :: test_name
        integer(ip), intent(in) :: i_shell

        integer(ip), parameter :: error_origin = 4200
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: context
        procedure(get_response_cs_type), pointer :: get_response_cs
        procedure(get_response_os_type), pointer :: get_response_os
        real(rp), target :: dm(n_ao, n_ao, i_shell), response(n_ao, n_ao, i_shell)
        integer(ip) :: error
        character(len=:), allocatable :: suffix

        ! assume tests pass
        test_passed = .true.
        suffix = " for the "//trim(shell_names(i_shell))//" case."

        ! call a response function with a random density matrix displacement and check
        ! that it receives the displacement and the host context and that its response
        ! is returned
        call setup_settings(settings, context)
        call arm_host_context(settings, context)
        get_response_cs => mock_get_response_cs
        get_response_os => mock_get_response_os
        call random_number(dm)
        call respond()
        if (error /= 0) then
            write(stderr, *) "test_"//test_name//" failed: Produced error"//suffix
            test_passed = .false.
        end if
        if (.not. all(is_close(response, mock_response_factor * dm))) then
            write(stderr, *) "test_"//test_name//" failed: Response not returned"// &
                suffix
            test_passed = .false.
        end if
        if (.not. host_context_reached(test_name, context)) test_passed = .false.

        ! let the function fail and check that its error is passed on with its origin
        context%mock_error = 3
        call respond()
        if (error /= error_get_response + 3) then
            write(stderr, *) "test_"//test_name// &
                " failed: Error of the function not passed on with its origin"//suffix
            test_passed = .false.
        end if
        context%mock_error = 0

        ! let the function return a response that is not finite, which has to be
        ! reported with the origin of the object and an error message
        call setup_error_logging(settings, context)
        context%nan_output = 1
        call respond()
        context%nan_output = 0
        if (error /= error_origin + 1) then
            write(stderr, *) "test_"//test_name//" failed: Response that is not "// &
                "finite not reported with the origin of the object"//suffix
            test_passed = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_"//test_name//" failed: No error message "// &
                "printed for a response that is not finite"//suffix
            test_passed = .false.
        end if

    contains

        subroutine respond()
            !
            ! this subroutine calls the routine under test for the case
            !
            if (i_shell == 1) then
                call invoke_get_response_cs(get_response_cs, dm(:, :, 1), &
                                            response(:, :, 1), settings, error_origin, &
                                            error)
            else
                call invoke_get_response_os(get_response_os, dm, response, settings, &
                                            error_origin, error)
            end if

        end subroutine respond

    end function check_invoke_get_response

    logical(c_bool) function test_wire_solver_settings_extension() bind(C)
        !
        ! this function tests the subroutine which saves the host's callback functions
        ! and host contexts of solver settings in the host records of the levels of an
        ! extension and wires the role callback functions into the settings
        !
        use opentrustregion_core, only: &
            solver_settings_type, stability_settings_type, update_orbs_type, &
            obj_func_type, default_solver_settings, default_stability_settings
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use otr_common, only: orbital_settings_type, host_record_type, &
                              provided_roles_type, precond_callback, &
                              precond_pd_callback, project_callback, &
                              get_extra_trial_vectors_callback, conv_check_callback, &
                              stability_hess_x_callback, logger_callback, &
                              update_orbs_callback, obj_func_callback
        use otr_common_test_reference, only: same_callbacks
        use otr_common_mock, only: mock_update_orbs, mock_obj_func, mock_precond, &
                                   mock_precond_pd, mock_get_extra_trial_vectors

        type(mock_extension_type), target :: extension, wired_extension
        type(solver_settings_type) :: solver_settings, expected_settings
        type(stability_settings_type) :: expected_stability_settings
        type(host_record_type) :: expected_host, expected_stability_host
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: context, stability_context, log_context
        type(test_context_type), pointer :: expected_stability_context
        procedure(update_orbs_type), pointer :: update_orbs_funptr
        procedure(obj_func_type), pointer :: obj_func_funptr
        integer(ip) :: error, i_case, i_field
        character(len=40), parameter :: case_names(2) = &
            [character(len=40) :: "with nested settings of their own", &
             "with nested settings without their own"]
        character(len=55), parameter :: function_cases(4) = &
            [character(len=55) :: "settings another extension wired and the host's "// &
             "update", "settings another extension wired and the host's energy", &
             "settings no extension wired and a returned update", &
             "settings no extension wired and a returned energy"]
        character(len=27), parameter :: nested_fields(6) = &
            [character(len=27) :: "context", "preconditioner", "projection", &
             "logging function", "extra trial vector function", "convergence check"]

        ! assume tests pass
        test_wire_solver_settings_extension = .true.

        ! set up the settings of the extension and the host's orbital update and
        ! objective function
        call setup_settings(settings, context)
        update_orbs_funptr => mock_update_orbs
        obj_func_funptr => mock_obj_func

        ! the host record of the solver has to hold the host's callback functions
        expected_host = host_record_type( &
            update_orbs=mock_update_orbs, obj_func=mock_obj_func, &
            precond=mock_precond, precond_pd=mock_precond_pd, &
            project=mock_host_project, &
            get_extra_trial_vectors=mock_get_extra_trial_vectors, &
            conv_check=mock_host_conv_check, &
            stability_hess_x=mock_host_stability_hess_x, logger=mock_host_logger)

        ! wire solver settings with every callback function of the solver whose nested
        ! settings provide a context, a preconditioner, an extra trial vector function
        ! and a convergence check but no projection or logging function of their own,
        ! which have to be inherited from the solver, and solver settings whose nested
        ! settings provide nothing of their own and have to be left untouched
        do i_case = 1, size(case_names)
            call setup_host_solver_settings()
            if (i_case == 1) then
                solver_settings%stability_settings%context => stability_context
                solver_settings%stability_settings%precond => &
                    mock_host_stability_precond
                solver_settings%stability_settings%get_extra_trial_vectors => &
                    mock_host_stability_get_extra_trial_vectors
                solver_settings%stability_settings%conv_check => &
                    mock_host_stability_conv_check
            end if

            ! the host record of the stability check has to hold the nested settings'
            ! own callback functions, the solver's preconditioner, projection and
            ! logging function where the nested settings provide none, as the solver
            ! lets them inherit these, and the Hessian linear transformation of the
            ! stability check the solver settings hold, and the solver settings have to
            ! hand the role callback functions to every role the host provided, as
            ! nested settings of their own do for the roles they provided or inherit
            expected_settings = default_solver_settings
            expected_settings%precond => precond_callback
            expected_settings%precond_pd => precond_pd_callback
            expected_settings%project => project_callback
            expected_settings%get_extra_trial_vectors => &
                get_extra_trial_vectors_callback
            expected_settings%conv_check => conv_check_callback
            expected_settings%stability_hess_x => stability_hess_x_callback
            expected_settings%logger => logger_callback
            if (i_case == 1) then
                expected_stability_context => stability_context
                expected_stability_host = host_record_type( &
                    precond=mock_host_stability_precond, project=mock_host_project, &
                    stability_hess_x=mock_host_stability_hess_x, &
                    conv_check=mock_host_stability_conv_check, logger=mock_host_logger)
                expected_stability_host%get_extra_trial_vectors => &
                    mock_host_stability_get_extra_trial_vectors
                associate (nested => expected_settings%stability_settings)
                    nested%precond => precond_callback
                    nested%project => project_callback
                    nested%get_extra_trial_vectors => get_extra_trial_vectors_callback
                    nested%conv_check => conv_check_callback
                    nested%logger => logger_callback
                end associate
            else
                expected_stability_context => context
                expected_stability_host = host_record_type( &
                    precond=mock_precond, project=mock_host_project, &
                    stability_hess_x=mock_host_stability_hess_x, &
                    logger=mock_host_logger)
            end if

            ! wire the settings
            call extension%wire_solver_settings(solver_settings, settings, error, &
                                                update_orbs_funptr, obj_func_funptr)
            if (error /= 0) then
                write(stderr, *) "test_wire_solver_settings_extension failed: "// &
                    "Produced error "//trim(case_names(i_case))//"."
                test_wire_solver_settings_extension = .false.
            end if

            ! check that the host records hold the expected callback functions and the
            ! host context of their level, which the stability check inherits from the
            ! solver where the nested settings provide none
            if (.not. same_callbacks(extension%solver_level%host, expected_host) .or. &
                .not. associated(extension%solver_level%host%context, context)) then
                write(stderr, *) "test_wire_solver_settings_extension failed: Host "// &
                    "record of the solver wrong "//trim(case_names(i_case))//"."
                test_wire_solver_settings_extension = .false.
            end if
            if (.not. same_callbacks(extension%stability_level%host, &
                                     expected_stability_host) .or. &
                .not. associated(extension%stability_level%host%context, &
                                 expected_stability_context)) then
                write(stderr, *) "test_wire_solver_settings_extension failed: Host "// &
                    "record of the stability check wrong "//trim(case_names(i_case))// &
                    "."
                test_wire_solver_settings_extension = .false.
            end if

            ! check that the settings hold the expected role callback functions and the
            ! level of the solver as context, and nested settings of their own the
            ! level of the stability check, while nested settings without are left
            ! untouched to inherit the solver's
            if (.not. same_callbacks(solver_settings, expected_settings) .or. &
                .not. associated(solver_settings%context, extension%solver_level)) then
                write(stderr, *) "test_wire_solver_settings_extension failed: "// &
                    "Settings wired wrong "//trim(case_names(i_case))//"."
                test_wire_solver_settings_extension = .false.
            end if
            if ((associated(solver_settings%stability_settings%context) .neqv. &
                 i_case == 1) .or. (i_case == 1 .and. .not. associated( &
                     solver_settings%stability_settings%context, &
                     extension%stability_level))) then
                write(stderr, *) "test_wire_solver_settings_extension failed: "// &
                    "Context of the nested settings wrong "// &
                    trim(case_names(i_case))//"."
                test_wire_solver_settings_extension = .false.
            end if
        end do

        ! wire solver settings without callback functions or context for an object
        ! which performs the preconditioners, the projection and the extra trial
        ! vectors itself and wraps no orbital update or objective function of the host,
        ! into which the role callback functions of these roles have to be wired
        ! nonetheless, also into the nested settings with the level of the stability
        ! check, since the stability check does not inherit the extra trial vectors,
        ! while the host records stay empty
        solver_settings = default_solver_settings
        extension%provides = provided_roles_type(precond=.true., precond_pd=.true., &
                                                 project=.true., &
                                                 get_extra_trial_vectors=.true.)
        call extension%wire_solver_settings(solver_settings, settings, error)
        extension%provides = provided_roles_type()
        expected_settings = default_solver_settings
        expected_settings%precond => precond_callback
        expected_settings%precond_pd => precond_pd_callback
        expected_settings%project => project_callback
        expected_settings%get_extra_trial_vectors => get_extra_trial_vectors_callback
        associate (nested => expected_settings%stability_settings)
            nested%precond => precond_callback
            nested%project => project_callback
            nested%get_extra_trial_vectors => get_extra_trial_vectors_callback
        end associate
        if (error /= 0 .or. &
            .not. same_callbacks(solver_settings, expected_settings) .or. &
            .not. associated(solver_settings%context, extension%solver_level) .or. &
            .not. associated(solver_settings%stability_settings%context, &
                             extension%stability_level) .or. &
            .not. same_callbacks(extension%solver_level%host, host_record_type()) .or. &
            .not. same_callbacks(extension%stability_level%host, host_record_type())) &
            then
            write(stderr, *) "test_wire_solver_settings_extension failed: Settings "// &
                "wired wrong for an object performing roles itself."
            test_wire_solver_settings_extension = .false.
        end if

        ! wire solver settings whose nested settings provide a single callback function
        ! or context of their own, which has to suffice for them to be wired with the
        ! level of the stability check and the role callback functions for this one and
        ! for the preconditioner, projection and logging function they inherit, while
        ! the others stay unset
        do i_field = 1, size(nested_fields)
            call setup_host_solver_settings()
            expected_stability_settings = default_stability_settings
            expected_stability_settings%precond => precond_callback
            expected_stability_settings%project => project_callback
            expected_stability_settings%logger => logger_callback
            associate (nested => solver_settings%stability_settings)
                select case (trim(nested_fields(i_field)))
                case ("context")
                    nested%context => stability_context
                case ("preconditioner")
                    nested%precond => mock_host_stability_precond
                case ("projection")
                    nested%project => mock_host_stability_project
                case ("logging function")
                    nested%logger => mock_host_stability_logger
                case ("extra trial vector function")
                    nested%get_extra_trial_vectors => &
                        mock_host_stability_get_extra_trial_vectors
                    expected_stability_settings%get_extra_trial_vectors => &
                        get_extra_trial_vectors_callback
                case ("convergence check")
                    nested%conv_check => mock_host_stability_conv_check
                    expected_stability_settings%conv_check => conv_check_callback
                end select
                call extension%wire_solver_settings(solver_settings, settings, error, &
                                                    update_orbs_funptr, obj_func_funptr)
                if (.not. same_callbacks(nested, expected_stability_settings) .or. &
                    .not. associated(nested%context, extension%stability_level)) then
                    write(stderr, *) "test_wire_solver_settings_extension failed: "// &
                        "Nested settings with only a "//trim(nested_fields(i_field))// &
                        " of their own wired wrong."
                    test_wire_solver_settings_extension = .false.
                end if
            end associate
        end do

        ! wire solver settings another extension wired with the host's orbital update
        ! or objective function, or settings no extension wired with one a factory
        ! returned, which has to be refused with an error message, leaving the settings
        ! unwired
        call setup_error_logging(settings, log_context)
        do i_case = 1, size(function_cases)
            call setup_host_solver_settings()
            if (i_case <= 2) solver_settings%context => wired_extension%solver_level
            update_orbs_funptr => mock_update_orbs
            obj_func_funptr => mock_obj_func
            if (i_case == 2 .or. i_case == 3) then
                update_orbs_funptr => update_orbs_callback
            else
                obj_func_funptr => obj_func_callback
            end if
            log_context%log_message = ""
            call extension%wire_solver_settings(solver_settings, settings, error, &
                                                update_orbs_funptr, obj_func_funptr)
            if (error == 0 .or. log_context%log_message == "" .or. &
                .not. associated(solver_settings%precond, mock_precond)) then
                write(stderr, *) "test_wire_solver_settings_extension failed: "// &
                    "Functions not refused for "//trim(function_cases(i_case))//"."
                test_wire_solver_settings_extension = .false.
            end if
        end do

        ! wire solver settings another extension wired with the orbital update and
        ! objective function it returned, which the host record of the solver has to
        ! hold with the level of the other extension as host context
        call setup_host_solver_settings()
        solver_settings%context => wired_extension%solver_level
        update_orbs_funptr => update_orbs_callback
        obj_func_funptr => obj_func_callback
        call extension%wire_solver_settings(solver_settings, settings, error, &
                                            update_orbs_funptr, obj_func_funptr)
        if (error /= 0 .or. .not. associated(extension%solver_level%host%update_orbs, &
                                             update_orbs_callback) .or. &
            .not. associated(extension%solver_level%host%obj_func, &
                             obj_func_callback) .or. &
            .not. associated(extension%solver_level%host%context, &
                             wired_extension%solver_level)) then
            write(stderr, *) "test_wire_solver_settings_extension failed: Solver "// &
                "settings another extension wired not wired with the functions it "// &
                "returned."
            test_wire_solver_settings_extension = .false.
        end if

    contains

        subroutine setup_host_solver_settings()
            !
            ! this subroutine sets up the host's solver settings with every mock host
            ! callback function of the solver and with the host context, and nested
            ! settings that provide nothing
            !
            solver_settings = default_solver_settings
            solver_settings%context => context
            solver_settings%precond => mock_precond
            solver_settings%precond_pd => mock_precond_pd
            solver_settings%project => mock_host_project
            solver_settings%get_extra_trial_vectors => mock_get_extra_trial_vectors
            solver_settings%conv_check => mock_host_conv_check
            solver_settings%stability_hess_x => mock_host_stability_hess_x
            solver_settings%logger => mock_host_logger
            context%log_message = ""

        end subroutine setup_host_solver_settings

    end function test_wire_solver_settings_extension

    logical(c_bool) function test_wire_extension_solver_settings() bind(C)
        !
        ! this function tests the subroutine which points a new extension object at the
        ! record of the solver state, wires the solver settings with it and lets them
        ! take it over
        !
        use opentrustregion_core, only: solver_settings_type, solver_state_type, &
                                        update_orbs_type
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use otr_common, only: extension_solver_settings_type, extension_level_type, &
                              orbital_settings_type
        use otr_common_mock, only: mock_update_orbs

        type(extension_solver_settings_type), allocatable, target :: solver_settings
        type(solver_state_type), target :: state
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: log_context
        class(extension_type), allocatable, target :: object
        type(extension_level_type), pointer :: level, earlier_level
        procedure(update_orbs_type), pointer :: update_orbs_funptr
        integer(ip) :: i_object, error
        character(len=1) :: object_name

        ! assume tests pass
        test_wire_extension_solver_settings = .true.

        ! set up the settings of the objects and the solver settings
        call setup_settings(settings, log_context)
        allocate(solver_settings)

        ! wire the settings with two objects one after the other, each of which has to
        ! be taken over
        do i_object = 1, 2
            call setup_owned_mock_extension(object, i_object)
            call solver_settings%wire(object, state, settings, error)
            if (error /= 0 .or. allocated(object)) then
                write(object_name, '(I1)') i_object
                write(stderr, *) "test_wire_extension_solver_settings failed: "// &
                    "Object "//object_name//" not wired and taken over."
                test_wire_extension_solver_settings = .false.
            end if
        end do

        ! the settings own both objects in the order of their wiring, their context
        ! reaches the latest one through its level and the host context its wiring
        ! saved the earlier one, since the objects are moved rather than copied, both
        ! have to read the record of the state, and no object may have been freed
        if (.not. allocated(solver_settings%extensions)) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "not owned by the settings."
            test_wire_extension_solver_settings = .false.
            return
        end if
        if (size(solver_settings%extensions) /= 2) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "not owned by the settings."
            test_wire_extension_solver_settings = .false.
            return
        end if
        level => solver_settings%extensions(2)%object%solver_level
        earlier_level => solver_settings%extensions(1)%object%solver_level
        if (.not. associated(solver_settings%context, level)) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Settings "// &
                "not wired with the latest object."
            test_wire_extension_solver_settings = .false.
        end if
        if (.not. associated(level%host%context, earlier_level)) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Latest "// &
                "object not wired over the earlier one."
            test_wire_extension_solver_settings = .false.
        end if
        if (owned_id(level) /= 2 .or. owned_id(earlier_level) /= 1) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "copied instead of moved."
            test_wire_extension_solver_settings = .false.
        end if
        if (.not. associated(level%extension%state, state) .or. &
            .not. associated(earlier_level%extension%state, state)) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "do not read the record of the state."
            test_wire_extension_solver_settings = .false.
        end if
        if (size(freed_extension_ids) /= 0) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Object "// &
                "freed while taken over."
            test_wire_extension_solver_settings = .false.
        end if

        ! wire the settings with a third object and the host's orbital update, which the
        ! wiring refuses for settings an extension wired, so that the object has to stay
        ! with the caller and the settings with the latest object
        call setup_error_logging(settings, log_context)
        call setup_owned_mock_extension(object, 3_ip)
        update_orbs_funptr => mock_update_orbs
        call solver_settings%wire(object, state, settings, error, update_orbs_funptr)
        if (error == 0 .or. .not. allocated(object) .or. &
            .not. associated(solver_settings%context, level)) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Error of "// &
                "the wiring not passed on or refused object taken over."
            test_wire_extension_solver_settings = .false.
        end if
        if (allocated(object)) deallocate(object)
        freed_extension_ids = [integer(ip) :: ]

        ! a copy of the settings through a dummy of the type of the solver settings, as
        ! the solver makes, neither copies nor frees the objects
        call copy_as_solver(solver_settings)
        if (size(freed_extension_ids) /= 0) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "copied or freed by a copy of the solver settings."
            test_wire_extension_solver_settings = .false.
        end if

        ! freeing the settings frees both objects
        deallocate(solver_settings)
        if (size(freed_extension_ids) /= 2 .or. minval(freed_extension_ids) /= 1 .or. &
            maxval(freed_extension_ids) /= 2) then
            write(stderr, *) "test_wire_extension_solver_settings failed: Objects "// &
                "not freed with the settings."
            test_wire_extension_solver_settings = .false.
        end if

    contains

        function owned_id(owned_level) result(id)
            !
            ! this function returns the identifier of the owned mock extension object
            ! the given level belongs to, or zero for another object
            !
            type(extension_level_type), intent(in) :: owned_level
            integer(ip) :: id

            id = 0
            select type (extension => owned_level%extension)
            type is (owned_mock_extension_type)
                id = extension%id
            end select

        end function owned_id

        subroutine copy_as_solver(copied_settings)
            !
            ! this subroutine copies solver settings through a dummy of the type of the
            ! solver settings, as the solver does
            !
            class(solver_settings_type), intent(in) :: copied_settings

            type(solver_settings_type) :: local_settings

            local_settings = copied_settings

        end subroutine copy_as_solver

    end function test_wire_extension_solver_settings

    logical(c_bool) function test_update_orbs_extension() bind(C)
        !
        ! this function tests the default orbital update of extension objects, which
        ! forwards to the host's one saved in the level of the object it receives as
        ! context, keeps the Hessian linear transformation it returns in the host
        ! records of both levels and returns the role callback function in its place
        !
        use opentrustregion_core, only: hess_x_type
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: update_orbs_extension, hess_x_callback
        use otr_common_mock, only: mock_hess_x
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: kappa(n_param), func, grad(n_param), h_diag(n_param)
        procedure(hess_x_type), pointer :: hess_x_funptr
        integer(ip) :: error, i_case
        character(len=*), parameter :: case_names(3) = &
            [character(len=58) :: "a host returning a Hessian linear transformation", &
             "a host returning none", &
             "a host returning none to an object performing its own"]

        ! assume tests pass
        test_update_orbs_extension = .true.

        ! set up a step
        call random_number(kappa)

        ! call the orbital update with the level of the solver as context, the only
        ! level that calls it, for a host returning a Hessian linear transformation,
        ! whose host records hold none before, for one returning none, whose host
        ! records hold one of an earlier call, and for one returning none to an object
        ! performing its own, and determine if it forwards to the host's orbital update
        ! with the host context of the level, returns its results and error, keeps the
        ! host's Hessian linear transformation in the host records of both levels and
        ! returns the role callback function where a Hessian linear transformation can
        ! be called
        do i_case = 1, size(case_names)
            call setup_mock_extension(extension, contexts(1), contexts(2))
            if (i_case > 1) extension%solver_level%host%update_orbs => &
                mock_host_update_orbs_no_hess_x
            extension%provides%hess_x = i_case == 3
            if (i_case == 1) then
                extension%solver_level%host%hess_x => null()
                extension%stability_level%host%hess_x => null()
            end if
            contexts(1)%mock_error = 3
            context => extension%solver_level
            call update_orbs_extension(extension, kappa, func, grad, h_diag, &
                                       hess_x_funptr, error, context)
            if (error /= 3) then
                write(stderr, *) "test_update_orbs_extension failed: Error of the "// &
                    "host's callback function not passed on for "// &
                    trim(case_names(i_case))//"."
                test_update_orbs_extension = .false.
            end if
            if (.not. is_close(func, sum(kappa)) .or. &
                .not. all(is_close(grad, 2.0_rp * kappa)) .or. &
                .not. all(is_close(h_diag, 3.0_rp * kappa))) then
                write(stderr, *) "test_update_orbs_extension failed: Results of "// &
                    "the host's callback function not returned for "// &
                    trim(case_names(i_case))//"."
                test_update_orbs_extension = .false.
            end if
            if (.not. check_forwarded("update_orbs_extension", 1_ip, "update_orbs", &
                                      contexts, trim(case_names(i_case)))) &
                test_update_orbs_extension = .false.
            if ((i_case == 1 .and. .not. ( &
                associated(extension%solver_level%host%hess_x, mock_hess_x) .and. &
                associated(extension%stability_level%host%hess_x, mock_hess_x))) .or. &
                (i_case > 1 .and. &
                 (associated(extension%solver_level%host%hess_x) .or. &
                  associated(extension%stability_level%host%hess_x)))) then
                write(stderr, *) "test_update_orbs_extension failed: Hessian "// &
                    "linear transformation of the host not kept in the host "// &
                    "records of both levels for "//trim(case_names(i_case))//"."
                test_update_orbs_extension = .false.
            end if
            if ((i_case == 2 .and. associated(hess_x_funptr)) .or. &
                (i_case /= 2 .and. .not. associated(hess_x_funptr, hess_x_callback))) &
                then
                write(stderr, *) "test_update_orbs_extension failed: Role callback "// &
                    "function of the Hessian linear transformation returned "// &
                    "wrongly for "//trim(case_names(i_case))//"."
                test_update_orbs_extension = .false.
            end if
        end do

    end function test_update_orbs_extension

    logical(c_bool) function test_obj_func_extension() bind(C)
        !
        ! this function tests the default objective function of extension objects, which
        ! forwards to the host's one saved in the level of the object it receives as
        ! context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: obj_func_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: kappa(n_param), func
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=8) :: "obj_func", "obj_func"]

        ! assume tests pass
        test_obj_func_extension = .true.

        ! set up a step
        call random_number(kappa)

        ! call the objective function with the levels of the solver and of the
        ! stability check as context and determine if it forwards to the host's one of
        ! the level with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            func = obj_func_extension(extension, kappa, error, context)
            if (error /= 3) then
                write(stderr, *) "test_obj_func_extension failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_obj_func_extension = .false.
            end if
            if (.not. is_close(func, sum(kappa))) then
                write(stderr, *) "test_obj_func_extension failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_obj_func_extension = .false.
            end if
            if (.not. check_forwarded("obj_func_extension", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_obj_func_extension = .false.
        end do

    end function test_obj_func_extension

    logical(c_bool) function test_hess_x_extension() bind(C)
        !
        ! this function tests the default Hessian linear transformation of extension
        ! objects, which forwards to the one the host's orbital update returned, saved
        ! in the level of the object it receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: hess_x_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_hess_x_extension = .true.

        ! set up a vector
        call random_number(x)

        ! call the Hessian linear transformation with the levels of the solver and of
        ! the stability check as context, which both call it, and determine if it
        ! forwards to the host's one of the level with its host context and returns its
        ! result and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            call hess_x_extension(extension, x, hess_x, error, context)
            if (error /= 3) then
                write(stderr, *) "test_hess_x_extension failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_hess_x_extension = .false.
            end if
            if (.not. all(is_close(hess_x, 4.0_rp * x))) then
                write(stderr, *) "test_hess_x_extension failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_hess_x_extension = .false.
            end if
            if (.not. check_forwarded("hess_x_extension", i_level, "hess_x", &
                                      contexts)) test_hess_x_extension = .false.
        end do

    end function test_hess_x_extension

    logical(c_bool) function test_precond_extension() bind(C)
        !
        ! this function tests the default level-shifted preconditioner of extension
        ! objects, which forwards to the host's one saved in the level of the object it
        ! receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: precond_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: residual(n_param), precond_residual(n_param)
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=17) :: "precond", "stability_precond"]

        ! assume tests pass
        test_precond_extension = .true.

        ! set up a vector
        call random_number(residual)

        ! call the preconditioner with the levels of the solver and of the stability
        ! check as context and determine if it forwards to the host's one of the level
        ! with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            call precond_extension(extension, residual, 2.0_rp, precond_residual, &
                                   error, context)
            if (error /= 3) then
                write(stderr, *) "test_precond_extension failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_precond_extension = .false.
            end if
            if (.not. all(is_close(precond_residual, 2.0_rp * residual))) then
                write(stderr, *) "test_precond_extension failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_precond_extension = .false.
            end if
            if (.not. check_forwarded("precond_extension", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_precond_extension = .false.
        end do

    end function test_precond_extension

    logical(c_bool) function test_precond_pd_extension() bind(C)
        !
        ! this function tests the default positive-definite preconditioner of extension
        ! objects, which forwards to the host's one saved in the level of the object it
        ! receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: precond_pd_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: residual(n_param), precond_residual(n_param)
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=10) :: "precond_pd", "precond_pd"]

        ! assume tests pass
        test_precond_pd_extension = .true.

        ! set up a vector
        call random_number(residual)

        ! call the preconditioner with the levels of the solver and of the stability
        ! check as context and determine if it forwards to the host's one of the level
        ! with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            call precond_pd_extension(extension, residual, precond_residual, error, &
                                      context)
            if (error /= 3) then
                write(stderr, *) "test_precond_pd_extension failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_precond_pd_extension = .false.
            end if
            if (.not. all(is_close(precond_residual, 3.0_rp * residual))) then
                write(stderr, *) "test_precond_pd_extension failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_precond_pd_extension = .false.
            end if
            if (.not. check_forwarded("precond_pd_extension", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_precond_pd_extension = .false.
        end do

    end function test_precond_pd_extension

    logical(c_bool) function test_project_extension() bind(C)
        !
        ! this function tests the default projection of extension objects, which
        ! forwards to the host's one saved in the level of the object it receives as
        ! context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: project_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: vector(n_param), projected(n_param)
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=17) :: "project", "stability_project"]

        ! assume tests pass
        test_project_extension = .true.

        ! set up a vector
        call random_number(vector)

        ! call the projection with the levels of the solver and of the stability check
        ! as context and determine if it forwards to the host's one of the level with
        ! its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            projected = vector
            call project_extension(extension, projected, error, context)
            if (error /= 3) then
                write(stderr, *) "test_project_extension failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_project_extension = .false.
            end if
            if (.not. all(is_close(projected, 2.0_rp * vector))) then
                write(stderr, *) "test_project_extension failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_project_extension = .false.
            end if
            if (.not. check_forwarded("project_extension", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_project_extension = .false.
        end do

    end function test_project_extension

    logical(c_bool) function test_get_extra_trial_vectors_extension() bind(C)
        !
        ! this function tests the default extra trial vector function of extension
        ! objects, which forwards to the host's one saved in the level of the object it
        ! receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: get_extra_trial_vectors_extension
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: trial_vectors(n_param, 2)
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=33) :: "get_extra_trial_vectors", &
             "stability_get_extra_trial_vectors"]

        ! assume tests pass
        test_get_extra_trial_vectors_extension = .true.

        ! call the extra trial vector function with the levels of the solver and of the
        ! stability check as context and determine if it forwards to the host's one of
        ! the level with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            call get_extra_trial_vectors_extension(extension, trial_vectors, error, &
                                                   context)
            if (error /= 3) then
                write(stderr, *) "test_get_extra_trial_vectors_extension failed: "// &
                    "Error of the host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_get_extra_trial_vectors_extension = .false.
            end if
            if (.not. all(is_close(trial_vectors(:, 2), 2.0_rp))) then
                write(stderr, *) "test_get_extra_trial_vectors_extension failed: "// &
                    "Result of the host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_get_extra_trial_vectors_extension = .false.
            end if
            if (.not. check_forwarded("get_extra_trial_vectors_extension", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_get_extra_trial_vectors_extension = .false.
        end do

    end function test_get_extra_trial_vectors_extension

    logical(c_bool) function test_extension_level() bind(C)
        !
        ! this function tests the function which returns the level of an extension
        ! object a callback function receives as context
        !
        use otr_common, only: extension_level
        use test_reference, only: host_context

        type(mock_extension_type), target :: extension
        class(*), pointer :: context

        ! assume tests pass
        test_extension_level = .true.

        ! a level has to be returned
        context => extension%stability_level
        if (.not. associated(extension_level(context), extension%stability_level)) then
            write(stderr, *) "test_extension_level failed: Level not returned."
            test_extension_level = .false.
        end if

        ! a context of another type has to return none
        context => host_context
        if (associated(extension_level(context))) then
            write(stderr, *) "test_extension_level failed: Level returned for a "// &
                "context of another type."
            test_extension_level = .false.
        end if

        ! a missing context has to return none
        context => null()
        if (associated(extension_level(context))) then
            write(stderr, *) "test_extension_level failed: Level returned without "// &
                "a context."
            test_extension_level = .false.
        end if

    end function test_extension_level

    logical(c_bool) function test_update_orbs_callback() bind(C)
        !
        ! this function tests the orbital update, which dispatches to the extension
        ! object whose level it receives as context
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common, only: update_orbs_callback
        use otr_common_mock, only: mock_hess_x
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: kappa(n_param), func, grad(n_param), h_diag(n_param)
        procedure(hess_x_type), pointer :: hess_x_funptr
        integer(ip) :: error

        ! assume tests pass
        test_update_orbs_callback = .true.

        ! set up a step
        call random_number(kappa)

        ! call the orbital update with the level of the solver as context and determine
        ! if it calls that of the object with the level and returns its results, Hessian
        ! linear transformation and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        context => extension%solver_level
        call update_orbs_callback(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                  context)
        if (.not. check_role_called("update_orbs_callback", extension, "update_orbs", &
                                    context)) test_update_orbs_callback = .false.
        if (error /= 3) then
            write(stderr, *) "test_update_orbs_callback failed: Error of the "// &
                "object not passed on."
            test_update_orbs_callback = .false.
        end if
        if (.not. is_close(func, sum(kappa)) .or. &
            .not. all(is_close(grad, 2.0_rp * kappa)) .or. &
            .not. all(is_close(h_diag, 3.0_rp * kappa))) then
            write(stderr, *) "test_update_orbs_callback failed: Results of the "// &
                "object not returned."
            test_update_orbs_callback = .false.
        end if
        if (.not. associated(hess_x_funptr, mock_hess_x)) then
            write(stderr, *) "test_update_orbs_callback failed: Hessian linear "// &
                "transformation of the object not returned."
            test_update_orbs_callback = .false.
        end if

        ! call the orbital update without a level, which has to produce an error and no
        ! Hessian linear transformation
        context => null()
        call update_orbs_callback(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                  context)
        if (error /= 1) then
            write(stderr, *) "test_update_orbs_callback failed: No error produced "// &
                "without a level."
            test_update_orbs_callback = .false.
        end if
        if (associated(hess_x_funptr)) then
            write(stderr, *) "test_update_orbs_callback failed: Hessian linear "// &
                "transformation returned without a level."
            test_update_orbs_callback = .false.
        end if

    end function test_update_orbs_callback

    logical(c_bool) function test_obj_func_callback() bind(C)
        !
        ! this function tests the objective function, which dispatches to the extension
        ! object whose level it receives as context
        !
        use otr_common, only: obj_func_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: kappa(n_param), func
        integer(ip) :: error, i_level

        ! assume tests pass
        test_obj_func_callback = .true.

        ! set up a step
        call random_number(kappa)

        ! call the objective function with the levels of the solver and of the
        ! stability check as context and determine if it calls that of the object with
        ! the level and returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            func = obj_func_callback(kappa, error, context)
            if (.not. check_role_called("obj_func_callback", extension, "obj_func", &
                                        context, "the "//trim(level_names(i_level)))) &
                test_obj_func_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_obj_func_callback failed: Error of the "// &
                    "object not passed on for the "//trim(level_names(i_level))//"."
                test_obj_func_callback = .false.
            end if
            if (.not. is_close(func, sum(kappa))) then
                write(stderr, *) "test_obj_func_callback failed: Result of the "// &
                    "object not returned for the "//trim(level_names(i_level))//"."
                test_obj_func_callback = .false.
            end if
        end do

        ! call the objective function without a level, which has to produce an error
        context => null()
        func = obj_func_callback(kappa, error, context)
        if (error /= 1) then
            write(stderr, *) "test_obj_func_callback failed: No error produced "// &
                "without a level."
            test_obj_func_callback = .false.
        end if

    end function test_obj_func_callback

    logical(c_bool) function test_hess_x_callback() bind(C)
        !
        ! this function tests the Hessian linear transformation, which dispatches to
        ! the extension object whose level it receives as context
        !
        use otr_common, only: hess_x_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_hess_x_callback = .true.

        ! set up a vector
        call random_number(x)

        ! call the Hessian linear transformation with the levels of the solver and of
        ! the stability check as context, which both call it, and determine if it calls
        ! that of the object with the level and returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            call hess_x_callback(x, hess_x, error, context)
            if (.not. check_role_called("hess_x_callback", extension, "hess_x", &
                                        context, "the "//trim(level_names(i_level)))) &
                test_hess_x_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_hess_x_callback failed: Error of the object "// &
                    "not passed on for the "//trim(level_names(i_level))//"."
                test_hess_x_callback = .false.
            end if
            if (.not. all(is_close(hess_x, 4.0_rp * x))) then
                write(stderr, *) "test_hess_x_callback failed: Result of the "// &
                    "object not returned for the "//trim(level_names(i_level))//"."
                test_hess_x_callback = .false.
            end if
        end do

        ! call the Hessian linear transformation without a level, which has to produce
        ! an error
        context => null()
        call hess_x_callback(x, hess_x, error, context)
        if (error /= 1) then
            write(stderr, *) "test_hess_x_callback failed: No error produced "// &
                "without a level."
            test_hess_x_callback = .false.
        end if

    end function test_hess_x_callback

    logical(c_bool) function test_precond_callback() bind(C)
        !
        ! this function tests the level-shifted preconditioner, which dispatches to the
        ! extension object whose level it receives as context
        !
        use otr_common, only: precond_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: residual(n_param), precond_residual(n_param)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_precond_callback = .true.

        ! set up a vector
        call random_number(residual)

        ! call the level-shifted preconditioner with the levels of the solver and of the
        ! stability check as context and determine if it calls that of the object with
        ! the level and returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            call precond_callback(residual, 2.0_rp, precond_residual, error, context)
            if (.not. check_role_called("precond_callback", extension, "precond", &
                                        context, "the "//trim(level_names(i_level)))) &
                test_precond_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_precond_callback failed: Error of the "// &
                    "object not passed on for the "//trim(level_names(i_level))//"."
                test_precond_callback = .false.
            end if
            if (.not. all(is_close(precond_residual, 2.0_rp * residual))) then
                write(stderr, *) "test_precond_callback failed: Result of the "// &
                    "object not returned for the "//trim(level_names(i_level))//"."
                test_precond_callback = .false.
            end if
        end do

        ! call the level-shifted preconditioner without a level, which has to produce
        ! an error
        context => null()
        call precond_callback(residual, 2.0_rp, precond_residual, error, context)
        if (error /= 1) then
            write(stderr, *) "test_precond_callback failed: No error produced "// &
                "without a level."
            test_precond_callback = .false.
        end if

    end function test_precond_callback

    logical(c_bool) function test_precond_pd_callback() bind(C)
        !
        ! this function tests the positive-definite preconditioner, which dispatches to
        ! the extension object whose level it receives as context
        !
        use otr_common, only: precond_pd_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: residual(n_param), precond_residual(n_param)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_precond_pd_callback = .true.

        ! set up a vector
        call random_number(residual)

        ! call the positive-definite preconditioner with the levels of the solver and
        ! of the stability check as context and determine if it calls that of the
        ! object with the level and returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            call precond_pd_callback(residual, precond_residual, error, context)
            if (.not. check_role_called( &
                "precond_pd_callback", extension, "precond_pd", context, &
                "the "//trim(level_names(i_level)))) test_precond_pd_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_precond_pd_callback failed: Error of the "// &
                    "object not passed on for the "//trim(level_names(i_level))//"."
                test_precond_pd_callback = .false.
            end if
            if (.not. all(is_close(precond_residual, 3.0_rp * residual))) then
                write(stderr, *) "test_precond_pd_callback failed: Result of the "// &
                    "object not returned for the "//trim(level_names(i_level))//"."
                test_precond_pd_callback = .false.
            end if
        end do

        ! call the positive-definite preconditioner without a level, which has to
        ! produce an error
        context => null()
        call precond_pd_callback(residual, precond_residual, error, context)
        if (error /= 1) then
            write(stderr, *) "test_precond_pd_callback failed: No error produced "// &
                "without a level."
            test_precond_pd_callback = .false.
        end if

    end function test_precond_pd_callback

    logical(c_bool) function test_project_callback() bind(C)
        !
        ! this function tests the projection, which dispatches to the extension object
        ! whose level it receives as context
        !
        use otr_common, only: project_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: vector(n_param), projected(n_param)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_project_callback = .true.

        ! set up a vector
        call random_number(vector)

        ! call the projection with the levels of the solver and of the stability check
        ! as context and determine if it calls that of the object with the level and
        ! returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            projected = vector
            call project_callback(projected, error, context)
            if (.not. check_role_called("project_callback", extension, "project", &
                                        context, "the "//trim(level_names(i_level)))) &
                test_project_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_project_callback failed: Error of the "// &
                    "object not passed on for the "//trim(level_names(i_level))//"."
                test_project_callback = .false.
            end if
            if (.not. all(is_close(projected, 2.0_rp * vector))) then
                write(stderr, *) "test_project_callback failed: Result of the "// &
                    "object not returned for the "//trim(level_names(i_level))//"."
                test_project_callback = .false.
            end if
        end do

        ! call the projection without a level, which has to produce an error
        context => null()
        projected = vector
        call project_callback(projected, error, context)
        if (error /= 1) then
            write(stderr, *) "test_project_callback failed: No error produced "// &
                "without a level."
            test_project_callback = .false.
        end if

    end function test_project_callback

    logical(c_bool) function test_get_extra_trial_vectors_callback() bind(C)
        !
        ! this function tests the extra trial vector function, which dispatches to the
        ! extension object whose level it receives as context
        !
        use otr_common, only: get_extra_trial_vectors_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        class(*), pointer :: context
        real(rp) :: trial_vectors(n_param, 2)
        integer(ip) :: error, i_level

        ! assume tests pass
        test_get_extra_trial_vectors_callback = .true.

        ! call the extra trial vector function with the levels of the solver and of the
        ! stability check as context and determine if it calls that of the object with
        ! the level and returns its result and error
        extension%mock_error = 3
        extension%solver_level%extension => extension
        extension%stability_level%extension => extension
        do i_level = 1, 2
            context => level_context(extension, i_level)
            extension%called_role = ""
            call get_extra_trial_vectors_callback(trial_vectors, error, context)
            if (.not. check_role_called("get_extra_trial_vectors_callback", extension, &
                                        "get_extra_trial_vectors", context, &
                                        "the "//trim(level_names(i_level)))) &
                test_get_extra_trial_vectors_callback = .false.
            if (error /= 3) then
                write(stderr, *) "test_get_extra_trial_vectors_callback failed: "// &
                    "Error of the object not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_get_extra_trial_vectors_callback = .false.
            end if
            if (.not. all(is_close(trial_vectors(:, 2), 2.0_rp))) then
                write(stderr, *) "test_get_extra_trial_vectors_callback failed: "// &
                    "Result of the object not returned for the "// &
                    trim(level_names(i_level))//"."
                test_get_extra_trial_vectors_callback = .false.
            end if
        end do

        ! call the extra trial vector function without a level, which has to produce an
        ! error
        context => null()
        call get_extra_trial_vectors_callback(trial_vectors, error, context)
        if (error /= 1) then
            write(stderr, *) "test_get_extra_trial_vectors_callback failed: No "// &
                "error produced without a level."
            test_get_extra_trial_vectors_callback = .false.
        end if

    end function test_get_extra_trial_vectors_callback

    logical(c_bool) function test_conv_check_callback() bind(C)
        !
        ! this function tests the convergence check of the solver or of its stability
        ! check, which forwards to the host's one saved in the level of an extension
        ! object it receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: conv_check_callback

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        logical :: converged
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=20) :: "conv_check", "stability_conv_check"]

        ! assume tests pass
        test_conv_check_callback = .true.

        ! call the convergence check with the levels of the solver and of the stability
        ! check as context and determine if it forwards to the host's one of the level
        ! with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            converged = conv_check_callback(error, context)
            if (error /= 3) then
                write(stderr, *) "test_conv_check_callback failed: Error of the "// &
                    "host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_conv_check_callback = .false.
            end if
            if (.not. converged) then
                write(stderr, *) "test_conv_check_callback failed: Result of the "// &
                    "host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_conv_check_callback = .false.
            end if
            if (.not. check_forwarded("conv_check_callback", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_conv_check_callback = .false.
        end do

        ! call the convergence check without a level, which has to produce an error
        context => null()
        converged = conv_check_callback(error, context)
        if (error /= 1) then
            write(stderr, *) "test_conv_check_callback failed: No error produced "// &
                "without a level."
            test_conv_check_callback = .false.
        end if

    end function test_conv_check_callback

    logical(c_bool) function test_stability_hess_x_callback() bind(C)
        !
        ! this function tests the Hessian linear transformation of the stability check,
        ! which forwards to the host's one saved in the level of an extension object it
        ! receives as context
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: stability_hess_x_callback
        use test_reference, only: n_param

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error, i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=16) :: "stability_hess_x", "stability_hess_x"]

        ! assume tests pass
        test_stability_hess_x_callback = .true.

        ! set up a vector
        call random_number(x)

        ! call the Hessian linear transformation with the levels of the solver and of
        ! the stability check as context and determine if it forwards to the host's one
        ! of the level with its host context and returns its results and error
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            contexts(i_level)%mock_error = 3
            context => level_context(extension, i_level)
            call stability_hess_x_callback(x, hess_x, error, context)
            if (error /= 3) then
                write(stderr, *) "test_stability_hess_x_callback failed: Error of "// &
                    "the host's callback function not passed on for the "// &
                    trim(level_names(i_level))//"."
                test_stability_hess_x_callback = .false.
            end if
            if (.not. all(is_close(hess_x, 4.0_rp * x))) then
                write(stderr, *) "test_stability_hess_x_callback failed: Result of "// &
                    "the host's callback function not returned for the "// &
                    trim(level_names(i_level))//"."
                test_stability_hess_x_callback = .false.
            end if
            if (.not. check_forwarded("stability_hess_x_callback", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_stability_hess_x_callback = .false.
        end do

        ! call the Hessian linear transformation without a level, which has to produce
        ! an error
        context => null()
        call stability_hess_x_callback(x, hess_x, error, context)
        if (error /= 1) then
            write(stderr, *) "test_stability_hess_x_callback failed: No error "// &
                "produced without a level."
            test_stability_hess_x_callback = .false.
        end if

    end function test_stability_hess_x_callback

    logical(c_bool) function test_logger_callback() bind(C)
        !
        ! this function tests the logging function, which forwards to the host's one
        ! saved in the level of an extension object it receives as context and discards
        ! the message without one
        !
        use opentrustregion_unit_tests, only: test_context_type
        use otr_common, only: logger_callback

        type(mock_extension_type), target :: extension
        type(test_context_type), target :: contexts(2)
        class(*), pointer :: context
        integer(ip) :: i_level
        character(len=*), parameter :: host_callbacks(2) = &
            [character(len=16) :: "logger", "stability_logger"]

        ! assume tests pass
        test_logger_callback = .true.

        ! log a message with the levels of the solver and of the stability check as
        ! context and determine if it reaches the host's logging function of the level
        ! with its host context
        do i_level = 1, 2
            call setup_mock_extension(extension, contexts(1), contexts(2))
            context => level_context(extension, i_level)
            call logger_callback("message", context)
            if (contexts(i_level)%log_message /= "message") then
                write(stderr, *) "test_logger_callback failed: Message not passed "// &
                    "to the host's logging function for the "// &
                    trim(level_names(i_level))//"."
                test_logger_callback = .false.
            end if
            if (.not. check_forwarded("logger_callback", i_level, &
                                      trim(host_callbacks(i_level)), contexts)) &
                test_logger_callback = .false.
        end do

        ! log a message without a level, which has to be discarded
        context => null()
        call logger_callback("message", context)

    end function test_logger_callback

    logical(c_bool) function test_invoke_evaluate_dm_cs() bind(C)
        !
        ! this function tests the subroutine which calls the closed-shell density
        ! matrix evaluating function of an orbital basis
        !
        test_invoke_evaluate_dm_cs = &
            check_invoke_evaluate_dm("invoke_evaluate_dm_cs", 1_ip)

    end function test_invoke_evaluate_dm_cs

    logical(c_bool) function test_invoke_evaluate_dm_os() bind(C)
        !
        ! this function tests the subroutine which calls the open-shell density matrix
        ! evaluating function of an orbital basis
        !
        test_invoke_evaluate_dm_os = &
            check_invoke_evaluate_dm("invoke_evaluate_dm_os", 2_ip)

    end function test_invoke_evaluate_dm_os

    logical(c_bool) function test_invoke_get_response_cs() bind(C)
        !
        ! this function tests the subroutine which calls the closed-shell response
        ! function of an orbital basis
        !
        test_invoke_get_response_cs = &
            check_invoke_get_response("invoke_get_response_cs", 1_ip)

    end function test_invoke_get_response_cs

    logical(c_bool) function test_invoke_get_response_os() bind(C)
        !
        ! this function tests the subroutine which calls the open-shell response
        ! function of an orbital basis
        !
        test_invoke_get_response_os = &
            check_invoke_get_response("invoke_get_response_os", 2_ip)

    end function test_invoke_get_response_os

    logical(c_bool) function test_invoke_init_hess() bind(C)
        !
        ! this function tests the subroutine which applies the initial Hessian of the
        ! settings
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common, only: orbital_settings_type, invoke_init_hess, error_init_hess
        use otr_common_mock, only: mock_init_hess, init_hess_diag
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use test_reference, only: n_param, arm_host_context, host_context_reached

        integer(ip), parameter :: error_origin = 4200
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: context
        procedure(hess_x_type), pointer :: init_hess_funptr
        real(rp) :: x(n_param), init_hess_x(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_invoke_init_hess = .true.

        ! apply an initial Hessian, which applies a diagonal, to a random vector and
        ! check that it receives the host context and that the result is returned
        call setup_settings(settings, context)
        call arm_host_context(settings, context)
        init_hess_funptr => mock_init_hess
        call random_number(x)
        call invoke_init_hess(init_hess_funptr, x, init_hess_x, settings, &
                              error_origin, error)
        if (error /= 0) then
            write(stderr, *) "test_invoke_init_hess failed: Produced error."
            test_invoke_init_hess = .false.
        end if
        if (.not. all(is_close(init_hess_x, init_hess_diag * x))) then
            write(stderr, *) "test_invoke_init_hess failed: Result not returned."
            test_invoke_init_hess = .false.
        end if
        if (.not. host_context_reached("invoke_init_hess", context)) &
            test_invoke_init_hess = .false.

        ! let the initial Hessian fail and check that its error is passed on with its
        ! origin
        context%mock_error = 3
        call invoke_init_hess(init_hess_funptr, x, init_hess_x, settings, &
                              error_origin, error)
        if (error /= error_init_hess + 3) then
            write(stderr, *) "test_invoke_init_hess failed: Error of the initial "// &
                "Hessian not passed on with its origin."
            test_invoke_init_hess = .false.
        end if
        context%mock_error = 0

        ! let the initial Hessian return a value that is not a number, which has to be
        ! reported with the origin of the object and an error message
        call setup_error_logging(settings, context)
        context%nan_output = 1
        call invoke_init_hess(init_hess_funptr, x, init_hess_x, settings, &
                              error_origin, error)
        context%nan_output = 0
        if (error /= error_origin + 1) then
            write(stderr, *) "test_invoke_init_hess failed: Result that is not "// &
                "finite not reported with the origin of the object."
            test_invoke_init_hess = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_invoke_init_hess failed: No error message "// &
                "printed for a result that is not finite."
            test_invoke_init_hess = .false.
        end if

    end function test_invoke_init_hess

    logical(c_bool) function test_invoke_obj_func_grad() bind(C)
        !
        ! this function tests the subroutine which calls the objective function of the
        ! settings, which also returns the gradient at the trial point
        !
        use otr_common, only: orbital_settings_type, obj_func_grad_type, &
                              invoke_obj_func_grad, error_obj_func_grad
        use otr_common_mock, only: mock_obj_func_grad
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use test_reference, only: n_param, arm_host_context, host_context_reached
        use, intrinsic :: ieee_arithmetic, only: ieee_class, ieee_positive_inf, &
                                                 operator(==)

        integer(ip), parameter :: error_origin = 4200
        type(orbital_settings_type) :: settings
        type(test_context_type), target :: context
        procedure(obj_func_grad_type), pointer :: obj_func_grad_funptr
        real(rp) :: kappa(n_param), grad(n_param), func
        integer(ip) :: error

        ! assume tests pass
        test_invoke_obj_func_grad = .true.

        ! call an objective function, which returns the sum of the step as the energy
        ! and twice the step as the gradient, with a random step and check that it
        ! receives the host context and that both are returned
        call setup_settings(settings, context)
        call arm_host_context(settings, context)
        obj_func_grad_funptr => mock_obj_func_grad
        call random_number(kappa)
        call invoke_obj_func_grad(obj_func_grad_funptr, kappa, func, grad, settings, &
                                  error_origin, error)
        if (error /= 0) then
            write(stderr, *) "test_invoke_obj_func_grad failed: Produced error."
            test_invoke_obj_func_grad = .false.
        end if
        if (.not. is_close(func, sum(kappa)) .or. &
            .not. all(is_close(grad, 2.0_rp * kappa))) then
            write(stderr, *) "test_invoke_obj_func_grad failed: Energy or gradient "// &
                "not returned."
            test_invoke_obj_func_grad = .false.
        end if
        if (.not. host_context_reached("invoke_obj_func_grad", context)) &
            test_invoke_obj_func_grad = .false.

        ! let the function fail and check that its error is passed on with its origin
        context%mock_error = 3
        call invoke_obj_func_grad(obj_func_grad_funptr, kappa, func, grad, settings, &
                                  error_origin, error)
        if (error /= error_obj_func_grad + 3) then
            write(stderr, *) "test_invoke_obj_func_grad failed: Error of the "// &
                "function not passed on with its origin."
            test_invoke_obj_func_grad = .false.
        end if
        context%mock_error = 0

        ! let the function return an energy and a gradient that are not a number, the
        ! energy has to count as infinite and the gradient of an infinite energy is not
        ! checked
        context%nan_output = -1
        call invoke_obj_func_grad(obj_func_grad_funptr, kappa, func, grad, settings, &
                                  error_origin, error)
        context%nan_output = 0
        if (error /= 0 .or. .not. ieee_class(func) == ieee_positive_inf) then
            write(stderr, *) "test_invoke_obj_func_grad failed: Energy that is not "// &
                "a number not returned as infinite without an error."
            test_invoke_obj_func_grad = .false.
        end if

        ! let the function return a finite energy and a gradient that is not a number,
        ! which has to be reported with the origin of the object and an error message
        call setup_error_logging(settings, context)
        context%nan_output = 2
        call invoke_obj_func_grad(obj_func_grad_funptr, kappa, func, grad, settings, &
                                  error_origin, error)
        context%nan_output = 0
        if (error /= error_origin + 1) then
            write(stderr, *) "test_invoke_obj_func_grad failed: Gradient that is "// &
                "not finite not reported with the origin of the object."
            test_invoke_obj_func_grad = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_invoke_obj_func_grad failed: No error message "// &
                "printed for a gradient that is not finite."
            test_invoke_obj_func_grad = .false.
        end if

    end function test_invoke_obj_func_grad

    logical(c_bool) function test_terms_x() bind(C)
        !
        ! this function tests the function which applies the first rank-1 terms of a
        ! quasi-Newton model to a vector
        !
        use otr_common, only: terms_x
        use test_reference, only: n_param

        real(rp) :: vectors(n_param, 3), coeffs(3), x(n_param), expected(n_param)
        integer(ip) :: k

        ! assume tests pass
        test_terms_x = .true.

        ! the first two of three random terms
        call random_number(vectors)
        call random_number(coeffs)
        call random_number(x)
        expected = 0.0_rp
        do k = 1, 2
            expected = expected + &
                       coeffs(k) * dot_product(vectors(:, k), x) * vectors(:, k)
        end do
        if (.not. all(is_close(terms_x(vectors, coeffs, 2_ip, x), expected))) then
            write(stderr, *) "test_terms_x failed: Wrong sum of the first terms."
            test_terms_x = .false.
        end if

        ! no terms
        if (.not. all(is_close(terms_x(vectors, coeffs, 0_ip, x), 0.0_rp, 0.0_rp))) then
            write(stderr, *) "test_terms_x failed: Terms applied although there "// &
                "are none."
            test_terms_x = .false.
        end if

    end function test_terms_x

    logical(c_bool) function test_sr1_terms() bind(C)
        !
        ! this function tests the subroutine which returns the rank-1 terms of the SR1
        ! updates of an initial Hessian, by comparing with the recursive SR1 update of
        ! a dense matrix
        !
        use otr_common, only: sr1_terms
        use opentrustregion_unit_tests, only: generate_random_symm_matrix
        use test_reference, only: n_param

        real(rp) :: init(n_param, n_param), steps(n_param, 3), grad_diffs(n_param, 3), &
                    orthogonal(n_param), vectors(n_param, 3), coeffs(3), &
                    model(n_param, n_param)
        integer(ip) :: n_terms, k
        logical :: kept(3)

        ! assume tests pass
        test_sr1_terms = .true.

        ! three pairs, whose gradient differences, five times the steps plus noise,
        ! keep the denominators well away from zero, of which the second has a residual
        ! orthogonal to its step, so that it has to be skipped
        init = generate_random_symm_matrix(n_param)
        call random_number(steps)
        call random_number(grad_diffs)
        grad_diffs = 5.0_rp * steps + grad_diffs - 0.5_rp
        call random_number(orthogonal)
        orthogonal = orthogonal - dot_product(orthogonal, steps(:, 2)) / &
                     dot_product(steps(:, 2), steps(:, 2)) * steps(:, 2)
        grad_diffs(:, 2) = matmul(ref_sr1_update( &
            init, steps(:, :1), grad_diffs(:, :1)), steps(:, 2)) + orthogonal
        call sr1_terms(steps, grad_diffs, matmul(init, steps), vectors, coeffs, &
                       n_terms, kept)
        if (n_terms /= 2 .or. any(kept .neqv. [.true., .false., .true.])) then
            write(stderr, *) "test_sr1_terms failed: Pair with a residual "// &
                "orthogonal to its step not skipped."
            test_sr1_terms = .false.
        end if
        model = init
        do k = 1, n_terms
            model = model + coeffs(k) * spread(vectors(:, k), 2, n_param) * &
                    spread(vectors(:, k), 1, n_param)
        end do
        if (.not. all(is_close(model, ref_sr1_update(init, steps, grad_diffs)))) then
            write(stderr, *) "test_sr1_terms failed: Model differs from the "// &
                "recursive SR1 update."
            test_sr1_terms = .false.
        end if
        if (.not. all(is_close(matmul(model, steps(:, 3)), grad_diffs(:, 3)))) then
            write(stderr, *) "test_sr1_terms failed: Model does not satisfy the "// &
                "secant condition of the last pair."
            test_sr1_terms = .false.
        end if

    end function test_sr1_terms

    logical(c_bool) function test_bfgs_terms() bind(C)
        !
        ! this function tests the subroutine which returns the rank-1 terms of the BFGS
        ! updates of an initial Hessian, by comparing with the recursive BFGS update of
        ! a dense matrix
        !
        use otr_common, only: bfgs_terms
        use test_reference, only: n_param

        real(rp) :: init(n_param, n_param), steps(n_param, 4), grad_diffs(n_param, 4), &
                    vectors(n_param, 8), coeffs(8), model(n_param, n_param)
        integer(ip) :: n_terms, k
        logical :: kept(4)

        ! assume tests pass
        test_bfgs_terms = .true.

        ! four pairs for an initial Hessian negative along the last axis: the first
        ! with positive curvature and a step orthogonal to the last axis, the second
        ! with negative curvature, the third with positive curvature along the last
        ! axis, along which the model so far is still negative, and the fourth with
        ! positive curvature and a step mostly within the first two axes, so that the
        ! second and the third have to be skipped
        init = diagonal_matrix([2.0_rp, 3.0_rp, -1.0_rp])
        call random_number(steps)
        steps = steps + 0.5_rp
        steps(n_param, 1) = 0.0_rp
        grad_diffs(:, 1) = [4.0_rp, 5.0_rp, 6.0_rp] * steps(:, 1)
        grad_diffs(:, 2) = -steps(:, 2)
        steps(:, 3) = [0.0_rp, 0.0_rp, 1.0_rp]
        grad_diffs(:, 3) = 2.0_rp * steps(:, 3)
        steps(n_param, 4) = 0.1_rp * steps(n_param, 4)
        call random_number(grad_diffs(:, 4))
        grad_diffs(:, 4) = [4.0_rp, 5.0_rp, 6.0_rp] * steps(:, 4) + &
                           0.1_rp * grad_diffs(:, 4)
        call bfgs_terms(steps, grad_diffs, matmul(init, steps), vectors, coeffs, &
                        n_terms, kept)
        if (n_terms /= 4 .or. any(kept .neqv. [.true., .false., .false., .true.])) then
            write(stderr, *) "test_bfgs_terms failed: Pairs without positive "// &
                "curvature in the pair or the model not skipped."
            test_bfgs_terms = .false.
        end if
        model = init
        do k = 1, n_terms
            model = model + coeffs(k) * spread(vectors(:, k), 2, n_param) * &
                    spread(vectors(:, k), 1, n_param)
        end do
        if (.not. all(is_close(model, ref_bfgs_update(init, steps, grad_diffs)))) then
            write(stderr, *) "test_bfgs_terms failed: Model differs from the "// &
                "recursive BFGS update."
            test_bfgs_terms = .false.
        end if
        if (.not. all(is_close(matmul(model, steps(:, 4)), grad_diffs(:, 4)))) then
            write(stderr, *) "test_bfgs_terms failed: Model does not satisfy the "// &
                "secant condition of the last pair."
            test_bfgs_terms = .false.
        end if

    end function test_bfgs_terms

    logical(c_bool) function test_woodbury_x() bind(C)
        !
        ! this function tests the subroutine which applies the inverse of a
        ! quasi-Newton model by the Sherman-Morrison-Woodbury formula
        !
        use otr_common, only: woodbury_x
        use test_reference, only: n_param

        real(rp) :: diag(n_param), vectors(n_param, 3), coeffs(3), x(n_param), &
                    inv_x(n_param), model(n_param, n_param)
        integer(ip) :: k

        ! assume tests pass
        test_woodbury_x = .true.

        ! the first two of three terms, one of either sign, added to a positive
        ! diagonal, whose inverse applied to a vector solves the model's equation
        call random_number(diag)
        diag = diag + 1.0_rp
        call random_number(vectors)
        coeffs = [1.0_rp, -0.1_rp, 1e3_rp]
        call random_number(x)
        inv_x = x / diag
        call woodbury_x(vectors, coeffs, 2_ip, vectors / spread(diag, 2, 3), inv_x)
        model = diagonal_matrix(diag)
        do k = 1, 2
            model = model + coeffs(k) * spread(vectors(:, k), 2, n_param) * &
                    spread(vectors(:, k), 1, n_param)
        end do
        if (.not. all(is_close(matmul(model, inv_x), x))) then
            write(stderr, *) "test_woodbury_x failed: Inverse of the model wrong."
            test_woodbury_x = .false.
        end if

        ! a term that makes the identity singular, I - v v^T / |v|^2, exactly in
        ! floating point, leaves the inverse of the identity
        vectors(:, 1) = [1.0_rp, 1.0_rp, 0.0_rp]
        coeffs(1) = -0.5_rp
        inv_x = x
        call woodbury_x(vectors, coeffs, 1_ip, vectors, inv_x)
        if (.not. all(is_close(inv_x, x, 0.0_rp))) then
            write(stderr, *) "test_woodbury_x failed: Singular model did not leave "// &
                "the inverse of the initial matrix."
            test_woodbury_x = .false.
        end if

        ! no terms leave the inverse of the initial matrix
        inv_x = x
        call woodbury_x(vectors, coeffs, 0_ip, vectors, inv_x)
        if (.not. all(is_close(inv_x, x, 0.0_rp))) then
            write(stderr, *) "test_woodbury_x failed: Model without terms did not "// &
                "leave the inverse of the initial matrix."
            test_woodbury_x = .false.
        end if

    end function test_woodbury_x

    logical(c_bool) function test_check_evaluate_dm_orbital_basis() bind(C)
        !
        ! this function tests the subroutine which produces an error for an orbital
        ! basis set up without a density matrix evaluating function
        !
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging
        use otr_common_test_reference, only: shell_names

        type(mock_orbital_basis_type) :: basis
        type(test_context_type), target :: log_context
        integer(ip) :: i_shell, error

        ! assume tests pass
        test_check_evaluate_dm_orbital_basis = .true.

        ! set up the mock orbital basis with only error messages passed to the logging
        ! function
        call setup_settings(basis%settings, log_context)
        call setup_error_logging(basis%settings, log_context)

        ! check orbital bases with the density matrix evaluating function of either
        ! shell, which have to be accepted without an error message
        do i_shell = 1, 2
            basis%evaluate_dm_cs => null()
            basis%evaluate_dm_os => null()
            if (i_shell == 1) then
                basis%evaluate_dm_cs => mock_evaluate_dm_cs
            else
                basis%evaluate_dm_os => mock_evaluate_dm_os
            end if
            call basis%check_evaluate_dm(error)
            if (error /= 0 .or. log_context%log_message /= "") then
                write(stderr, *) "test_check_evaluate_dm_orbital_basis failed: "// &
                    "Orbital basis with a density matrix evaluating function "// &
                    "refused for the "//trim(shell_names(i_shell))//" case."
                test_check_evaluate_dm_orbital_basis = .false.
            end if
        end do

        ! check an orbital basis without one, which has to be refused with an error
        ! tagged with the error origin of the object and an error message
        basis%evaluate_dm_os => null()
        basis%error_origin = 4200
        call basis%check_evaluate_dm(error)
        if (error /= 4201) then
            write(stderr, *) "test_check_evaluate_dm_orbital_basis failed: No "// &
                "error returned without a density matrix evaluating function."
            test_check_evaluate_dm_orbital_basis = .false.
        end if
        if (log_context%log_message == "") then
            write(stderr, *) "test_check_evaluate_dm_orbital_basis failed: No "// &
                "error message printed without a density matrix evaluating function."
            test_check_evaluate_dm_orbital_basis = .false.
        end if

    end function test_check_evaluate_dm_orbital_basis

    logical(c_bool) function test_check_static_hess_eigen() bind(C)
        !
        ! this function tests the subroutine which converts the option of the
        ! eigendecomposition of the static part of the Hessian of the settings of an
        ! orbital basis to lowercase, replaces the sentinel by the default of the
        ! orbital basis, the first of its options, and returns an error with a message
        ! if the option is none of them
        !
        use otr_common, only: orbital_basis_settings_type, check_static_hess_eigen
        use opentrustregion_unit_tests, only: test_context_type, setup_error_logging

        character(len=8), parameter :: options(2) = &
            [character(len=8) :: "exact", "diagonal"]

        type(orbital_basis_settings_type) :: settings
        type(test_context_type), target :: log_context
        integer(ip) :: error, i_default

        ! assume tests pass
        test_check_static_hess_eigen = .true.

        ! check a known option in uppercase, which has to be accepted without an error
        ! message, converted to lowercase and kept instead of the default of the
        ! orbital basis
        call setup_error_logging(settings, log_context)
        settings%static_hess_eigen = "DIAGONAL"
        call check_static_hess_eigen(settings, options, error)
        if (error /= 0 .or. log_context%log_message /= "") then
            write(stderr, *) "test_check_static_hess_eigen failed: Known option "// &
                "refused."
            test_check_static_hess_eigen = .false.
        end if
        if (settings%static_hess_eigen /= "diagonal") then
            write(stderr, *) "test_check_static_hess_eigen failed: Option not kept "// &
                "in lowercase."
            test_check_static_hess_eigen = .false.
        end if

        ! check the sentinel, in uppercase and in lowercase, which has to be accepted
        ! without an error message and replaced by the default of the orbital basis,
        ! once for each option, so that a fixed replacement would not go unnoticed
        do i_default = 1, size(options)
            settings%static_hess_eigen = merge("NONE", "none", i_default == 1)
            call check_static_hess_eigen(settings, cshift(options, i_default - 1), &
                                         error)
            if (error /= 0 .or. log_context%log_message /= "") then
                write(stderr, *) "test_check_static_hess_eigen failed: Sentinel "// &
                    "refused for the "//trim(options(i_default))//" default."
                test_check_static_hess_eigen = .false.
            end if
            if (settings%static_hess_eigen /= options(i_default)) then
                write(stderr, *) "test_check_static_hess_eigen failed: Sentinel "// &
                    "not replaced by the "//trim(options(i_default))//" default."
                test_check_static_hess_eigen = .false.
            end if
        end do

        ! check an option the orbital basis does not have, which has to be refused with
        ! an error and an error message
        settings%static_hess_eigen = "diagonal"
        call check_static_hess_eigen(settings, options(:1), error)
        if (error /= 1) then
            write(stderr, *) "test_check_static_hess_eigen failed: No error "// &
                "returned for an option the orbital basis does not have."
            test_check_static_hess_eigen = .false.
        end if
        if (log_context%log_message == "") then
            write(stderr, *) "test_check_static_hess_eigen failed: No error "// &
                "message printed for an option the orbital basis does not have."
            test_check_static_hess_eigen = .false.
        end if

    end function test_check_static_hess_eigen

    logical(c_bool) function test_refresh_response_orbital_basis() bind(C)
        !
        ! this function tests the subroutine which rebuilds the response callbacks at
        ! the currently stored density matrix of an orbital basis
        !
        use otr_common, only: error_evaluate_dm
        use opentrustregion_unit_tests, only: test_context_type, setup_settings
        use otr_common_test_reference, only: n_ao, n_particle, n_occ, shell_names
        use test_reference, only: arm_host_context, host_context_reached

        type(test_context_type), target :: context
        type(mock_orbital_basis_type) :: basis
        real(rp), target :: dm_ao(n_ao, n_ao, n_particle)
        integer(ip) :: i, i_shell, error
        logical :: response_set
        character(len=:), allocatable :: case_name

        ! assume tests pass
        test_refresh_response_orbital_basis = .true.

        ! set up the mock orbital basis and a density matrix for every particle channel
        call setup_settings(basis%settings, context)
        call arm_host_context(basis%settings, context)
        basis%n_ao = n_ao
        do i = 1, n_particle
            dm_ao(:, :, i) = generate_random_density_matrix(n_ao, n_occ(i))
        end do

        ! loop over the closed-shell and the open-shell case
        do i_shell = 1, 2
            case_name = trim(shell_names(i_shell))

            ! store the density matrices of the particle channels of the case, set the
            ! mock density matrix evaluating function and mark the response as stale as
            ! density QN would after moving the density on its own
            basis%n_particle = i_shell
            basis%dm_ao => dm_ao(:, :, :i_shell)
            if (i_shell == 1) then
                basis%evaluate_dm_cs => mock_evaluate_dm_cs
            else
                basis%evaluate_dm_cs => null()
                basis%evaluate_dm_os => mock_evaluate_dm_os
            end if
            basis%response_stale = .true.
            mock_requests = [integer(ip) :: ]

            ! call routine and determine if the density matrix evaluating function was
            ! called for the stored density matrix to rebuild only the response and if
            ! the flag was cleared
            call basis%refresh_response(error)
            if (error /= 0) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Produced error for the "//case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
            if (.not. is_close(mock_dm_sum, sum(dm_ao(:, :, :i_shell)))) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Stored density matrix not evaluated for the "//case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
            if (size(mock_requests) /= 1) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Density matrix evaluating function was not called for the "// &
                    case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
            if (any(mock_requests /= 2)) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Incorrect outputs requested from density matrix evaluating "// &
                    "function for the "//case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
            if (i_shell == 1) then
                response_set = associated(basis%get_response_cs, mock_get_response_cs)
            else
                response_set = associated(basis%get_response_os, mock_get_response_os)
            end if
            if (.not. response_set) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Response function not updated for the "//case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
            if (basis%response_stale) then
                write(stderr, *) "test_refresh_response_orbital_basis failed: "// &
                    "Response still marked stale after being refreshed for the "// &
                    case_name//" case."
                test_refresh_response_orbital_basis = .false.
            end if
        end do

        ! check that the host context reached the callback functions unchanged
        if (.not. host_context_reached("refresh_response_orbital_basis", context)) &
            test_refresh_response_orbital_basis = .false.

        ! call routine with a failing density matrix evaluating function and determine
        ! if the error is passed on with its origin and the response stays marked stale
        context%mock_error = 1
        basis%response_stale = .true.
        call basis%refresh_response(error)
        if (error /= error_evaluate_dm + 1) then
            write(stderr, *) "test_refresh_response_orbital_basis failed: Error of "// &
                "the density matrix evaluating function not passed on with its origin."
            test_refresh_response_orbital_basis = .false.
        end if
        if (.not. basis%response_stale) then
            write(stderr, *) "test_refresh_response_orbital_basis failed: Response "// &
                "not marked stale after a failed refresh."
            test_refresh_response_orbital_basis = .false.
        end if

    end function test_refresh_response_orbital_basis

    logical(c_bool) function test_apply_static_inverse_orbital_basis() bind(C)
        !
        ! this function tests the function which applies the inverse of the static part
        ! of the Hessian of an orbital basis, level-shifted or positive definite, to a
        ! vector in its eigenbasis
        !
        use opentrustregion_core, only: precond_floor
        use otr_common, only: min_orbital_energy_diff
        use otr_common_test_reference, only: n_particle
        use test_reference, only: n_param

        type(mock_orbital_basis_type) :: basis
        real(rp) :: vector(n_param), divisors(n_param), mu

        ! assume tests pass
        test_apply_static_inverse_orbital_basis = .true.

        ! set up the open-shell mock orbital basis with random eigenvalue pairs of both
        ! signs, the first of which vanishes, and a random vector and level shift, the
        ! second eigenvalue pair
        call setup_mock_orbital_basis(basis, n_param)
        basis%n_particle = n_particle
        basis%eigval_pairs = basis%static_eigval_pairs
        basis%eigval_pairs(1) = 0.0_rp
        call random_number(vector)
        mu = basis%eigval_pairs(2)

        ! call function with the level shift and determine if the vector is divided by
        ! the shifted eigenvalue pairs, the one the level shift makes vanish being
        ! floored
        divisors = basis%eigval_pairs - mu
        divisors(2) = precond_floor
        if (.not. all(is_close(basis%apply_static_inverse(vector, mu) * divisors, &
                               vector))) then
            write(stderr, *) "test_apply_static_inverse_orbital_basis failed: "// &
                "Incorrect level-shifted inverse."
            test_apply_static_inverse_orbital_basis = .false.
        end if

        ! call function without a level shift and determine if the vector is divided by
        ! the magnitudes of the eigenvalue pairs, the vanishing one being floored
        divisors = max(abs(basis%eigval_pairs), 2.0_rp * min_orbital_energy_diff)
        if (.not. all(is_close(basis%apply_static_inverse(vector) * divisors, &
                               vector))) then
            write(stderr, *) "test_apply_static_inverse_orbital_basis failed: "// &
                "Incorrect positive-definite inverse."
            test_apply_static_inverse_orbital_basis = .false.
        end if

    end function test_apply_static_inverse_orbital_basis

    logical(c_bool) function test_precond_orbital_basis() bind(C)
        !
        ! this function tests the subroutine which applies a level-shifted
        ! preconditioner based on the eigendecomposition of the static part of the
        ! Hessian of an orbital basis
        !
        use opentrustregion_core, only: precond_floor
        use opentrustregion_unit_tests, only: test_context_type, setup_settings
        use test_reference, only: n_param

        type(test_context_type), target :: context
        type(mock_orbital_basis_type), target :: basis
        real(rp) :: residual(n_param), precond_residual(n_param), divisors(n_param), &
                    expected(n_param), mu
        integer(ip) :: error

        ! assume tests pass
        test_precond_orbital_basis = .true.

        ! set up the mock orbital basis with a stale eigendecomposition and settings,
        ! and a random residual and level shift
        call setup_mock_orbital_basis(basis, n_param)
        call setup_settings(basis%settings, context)
        call random_number(residual)
        mu = 0.3_rp

        ! construct the expected preconditioned residual from the eigenvalue pairs of
        ! the current static part
        divisors = basis%static_eigval_pairs - mu
        where (abs(divisors) < precond_floor) divisors = precond_floor
        expected = matmul(basis%eigvecs, &
                          matmul(transpose(basis%eigvecs), residual) / divisors)

        ! call routine and determine if values of the preconditioned residual match,
        ! which requires the eigendecomposition to be refreshed
        call basis%precond(residual, mu, precond_residual, error, &
                           level_context(basis, 1_ip))
        if (error /= 0) then
            write(stderr, *) "test_precond_orbital_basis failed: Produced error."
            test_precond_orbital_basis = .false.
        end if
        if (.not. is_at_most(norm2(precond_residual - expected), tol)) then
            write(stderr, *) "test_precond_orbital_basis failed: Incorrect "// &
                "preconditioned residual."
            test_precond_orbital_basis = .false.
        end if

    end function test_precond_orbital_basis

    logical(c_bool) function test_precond_pd_orbital_basis() bind(C)
        !
        ! this function tests the subroutine which applies the positive-definite
        ! preconditioner based on the eigendecomposition of the static part of the
        ! Hessian of an orbital basis
        !
        use otr_common, only: min_orbital_energy_diff
        use otr_common_test_reference, only: n_particle
        use opentrustregion_unit_tests, only: test_context_type, setup_settings
        use test_reference, only: n_param

        type(test_context_type), target :: context
        type(mock_orbital_basis_type), target :: basis
        real(rp) :: residual(n_param), precond_residual(n_param), divisors(n_param), &
                    expected(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_precond_pd_orbital_basis = .true.

        ! set up the open-shell mock orbital basis with a stale eigendecomposition and
        ! settings, a vanishing eigenvalue pair of the current static part, whose
        ! divisor is floored, and a random residual
        call setup_mock_orbital_basis(basis, n_param)
        basis%n_particle = n_particle
        basis%static_eigval_pairs(1) = 0.0_rp
        call setup_settings(basis%settings, context)
        call random_number(residual)

        ! construct the expected preconditioned residual from the eigenvalue pairs of
        ! the current static part
        divisors = max(abs(basis%static_eigval_pairs), 2.0_rp * min_orbital_energy_diff)
        expected = matmul(basis%eigvecs, &
                          matmul(transpose(basis%eigvecs), residual) / divisors)

        ! call routine and determine if values of the preconditioned residual match,
        ! which requires the eigendecomposition to be refreshed
        call basis%precond_pd(residual, precond_residual, error, &
                              level_context(basis, 1_ip))
        if (error /= 0) then
            write(stderr, *) "test_precond_pd_orbital_basis failed: Produced error."
            test_precond_pd_orbital_basis = .false.
        end if
        if (.not. is_at_most(norm2(precond_residual - expected), tol)) then
            write(stderr, *) "test_precond_pd_orbital_basis failed: Incorrect "// &
                "preconditioned residual."
            test_precond_pd_orbital_basis = .false.
        end if

    end function test_precond_pd_orbital_basis

    logical(c_bool) function test_fill_extra_trial_vectors_orbital_basis() bind(C)
        !
        ! this function tests the subroutine which fills the extra trial vectors with
        ! the rotations belonging to the most negative eigenvalue pairs of the static
        ! part of the Hessian of an orbital basis
        !
        use test_reference, only: n_param

        real(rp), parameter :: eigval_pairs(n_param) = [-0.2_rp, 0.4_rp, -0.7_rp]
        integer(ip), parameter :: n_extra = 3

        type(mock_orbital_basis_type) :: basis
        real(rp) :: trial_vectors(n_param, n_extra)

        ! assume tests pass
        test_fill_extra_trial_vectors_orbital_basis = .true.

        ! set up the mock orbital basis with a random eigenvector matrix
        call setup_mock_orbital_basis(basis, n_param)

        ! call routine for one positive and two negative eigenvalue pairs, and
        ! determine if the first two vectors are the rotations out of the eigenbasis of
        ! the unit vectors along the negative pairs, the eigenvectors at their indices,
        ! in increasing order of the pairs, and if the slot of the positive pair
        ! vanishes
        call basis%fill_extra_trial_vectors(eigval_pairs, trial_vectors)
        if (.not. is_at_most(norm2(trial_vectors(:, 1) - basis%eigvecs(:, 3)), &
                             tol) .or. &
            .not. is_at_most(norm2(trial_vectors(:, 2) - basis%eigvecs(:, 1)), tol)) &
            then
            write(stderr, *) "test_fill_extra_trial_vectors_orbital_basis failed: "// &
                "Incorrect extra trial vectors."
            test_fill_extra_trial_vectors_orbital_basis = .false.
        end if
        if (.not. is_at_most(norm2(trial_vectors(:, 3)), tol)) then
            write(stderr, *) "test_fill_extra_trial_vectors_orbital_basis failed: "// &
                "Slot without a negative eigenvalue pair does not vanish."
            test_fill_extra_trial_vectors_orbital_basis = .false.
        end if

    end function test_fill_extra_trial_vectors_orbital_basis

    logical(c_bool) function test_compute_sqrt_and_inv_sqrt() bind(C)
        !
        ! this function tests the subroutine which calculates the square root and
        ! inverse square root of a matrix and refuses a matrix which is not positive
        ! definite
        !
        use otr_common, only: compute_sqrt_and_inv_sqrt
        use opentrustregion_core, only: solver_settings_type
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging, identity_matrix

        type(test_context_type), target :: context
        integer(ip), parameter :: n = 3

        real(rp) :: a(n, n)
        real(rp), allocatable :: sqrt_a(:, :), inv_sqrt_a(:, :)
        type(solver_settings_type) :: settings
        integer(ip) :: error

        ! assume tests pass
        test_compute_sqrt_and_inv_sqrt = .true.

        ! set up the settings the routine logs through
        call setup_settings(settings, context)

        ! initialize a random symmetric positive definite matrix
        call random_number(a)
        a = matmul(a, transpose(a)) + real(n, kind=rp) * identity_matrix(n)

        ! call routine and determine if the square root squares to the matrix and if
        ! the inverse square root is its inverse
        call compute_sqrt_and_inv_sqrt(a, sqrt_a, inv_sqrt_a, settings, error)
        if (error /= 0) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: Produced error."
            test_compute_sqrt_and_inv_sqrt = .false.
            return
        end if
        if (.not. is_at_most(norm2(matmul(sqrt_a, sqrt_a) - a), tol)) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: Square root "// &
                "does not reproduce the matrix."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if
        if (.not. is_at_most(norm2(matmul(inv_sqrt_a, sqrt_a) - identity_matrix(n)), &
                             tol)) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: Inverse "// &
                "square root is not the inverse of the square root."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if
        if (.not. is_at_most(norm2(sqrt_a - transpose(sqrt_a)), tol)) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: Returned "// &
                "square root is not symmetric."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if
        if (.not. is_at_most(norm2(inv_sqrt_a - transpose(inv_sqrt_a)), tol)) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: Returned "// &
                "inverse square root is not symmetric."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if
        deallocate(sqrt_a, inv_sqrt_a)

        ! call routine for the matrix with a negative diagonal element, which no
        ! positive definite matrix has, and determine if an error is returned with an
        ! error message
        call setup_error_logging(settings, context)
        a(1, 1) = -a(1, 1)
        call compute_sqrt_and_inv_sqrt(a, sqrt_a, inv_sqrt_a, settings, error)
        if (error /= 1) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: No error "// &
                "returned for a matrix which is not positive definite."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if
        if (len_trim(context%log_message) == 0) then
            write(stderr, *) "test_compute_sqrt_and_inv_sqrt failed: No error "// &
                "message printed for a matrix which is not positive definite."
            test_compute_sqrt_and_inv_sqrt = .false.
        end if

    end function test_compute_sqrt_and_inv_sqrt

    logical(c_bool) function test_compute_inv_sqrt_near_identity() bind(C)
        !
        ! this function tests the subroutine which calculates the inverse square root
        ! of a matrix that is the identity up to a perturbation, from the series for a
        ! small perturbation and from the eigendecomposition for a larger one
        !
        use otr_common, only: compute_inv_sqrt_near_identity
        use opentrustregion_core, only: solver_settings_type
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              identity_matrix

        type(test_context_type), target :: context
        integer(ip), parameter :: n = 3
        character(len=*), parameter :: cases(2) = &
            ["small perturbation", "large perturbation"]

        real(rp) :: a(n, n), e(n, n)
        real(rp), allocatable :: inv_sqrt_a(:, :)
        type(solver_settings_type) :: settings
        integer(ip) :: error, icase

        ! assume tests pass
        test_compute_inv_sqrt_near_identity = .true.

        ! set up the settings the routine logs through
        call setup_settings(settings, context)

        do icase = 1, size(cases)
            ! perturb the identity by a random symmetric matrix of Frobenius norm 1e-9,
            ! for which the series applies, or by a random symmetric positive definite
            ! matrix, for which the eigendecomposition applies
            call random_number(e)
            if (icase == 1) then
                e = e + transpose(e)
                e = 1e-9_rp * e / norm2(e)
            else
                e = matmul(e, transpose(e)) + real(n, kind=rp) * identity_matrix(n)
            end if
            a = identity_matrix(n) + e

            ! call routine and determine if the result is symmetric and turns the
            ! matrix into the identity, X A X = I, which the symmetric inverse square
            ! root alone does
            call compute_inv_sqrt_near_identity(a, inv_sqrt_a, settings, error)
            if (error /= 0) then
                write(stderr, *) "test_compute_inv_sqrt_near_identity failed: "// &
                    "Produced error for "//cases(icase)//"."
                test_compute_inv_sqrt_near_identity = .false.
                cycle
            end if
            if (.not. is_at_most(norm2(matmul(inv_sqrt_a, matmul(a, inv_sqrt_a)) - &
                                       identity_matrix(n)), tol)) then
                write(stderr, *) "test_compute_inv_sqrt_near_identity failed: "// &
                    "Inverse square root X does not give X A X = I for "// &
                    cases(icase)//"."
                test_compute_inv_sqrt_near_identity = .false.
            end if
            if (.not. is_at_most(norm2(inv_sqrt_a - transpose(inv_sqrt_a)), tol)) then
                write(stderr, *) "test_compute_inv_sqrt_near_identity failed: "// &
                    "Returned inverse square root is not symmetric for "// &
                    cases(icase)//"."
                test_compute_inv_sqrt_near_identity = .false.
            end if
            deallocate(inv_sqrt_a)
        end do

    end function test_compute_inv_sqrt_near_identity

    logical(c_bool) function test_matrix_exponential() bind(C)
        !
        ! this function tests the function which calculates the matrix exponential of a
        ! real antisymmetric or symmetric matrix
        !
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, &
                                                 ieee_positive_inf
        use otr_common, only: matrix_exponential
        use opentrustregion_core, only: solver_settings_type
        use opentrustregion_unit_tests, only: test_context_type, setup_settings, &
                                              setup_error_logging

        type(test_context_type), target :: context
        integer(ip), parameter :: n = 2
        real(rp), parameter :: angles(3) = [0.0_rp, 0.3_rp, 200.0_rp]
        character(len=9), parameter :: case_names(3) = &
            [character(len=9) :: "vanishing", "small", "large"]
        character(len=13), parameter :: kind_names(2) = &
            [character(len=13) :: "antisymmetric", "symmetric"]
        character(len=48), parameter :: non_finite_names(3) = &
            [character(len=48) :: "a NaN entry", "an infinite entry", &
             "entries whose Frobenius norm overflows"]

        real(rp) :: a(n, n), expected(n, n)
        real(rp), allocatable :: exp_a(:, :)
        type(solver_settings_type) :: settings
        integer(ip) :: i, j, error
        character(len=:), allocatable :: case_name

        ! assume tests pass
        test_matrix_exponential = .true.

        ! set up the settings the routine logs through
        call setup_settings(settings, context)

        ! call routine for an antisymmetric and a symmetric matrix of a vanishing
        ! angle, a small angle and a large angle, whose matrix the routine has to scale
        ! down further before the expansion to stay accurate
        do j = 1, size(kind_names)
            do i = 1, size(angles)
                ! initialize antisymmetric matrix, whose exponential is the rotation
                ! matrix of the angle, or symmetric matrix with the eigenvectors (1, 1)
                ! and (1, -1) and the eigenvalues 0 and -2 times the angle, as the
                ! negative semidefinite ones of an exponential sum
                if (j == 1) then
                    a = reshape([0.0_rp, -angles(i), &
                                 angles(i), 0.0_rp], [n, n])
                    expected = reshape([cos(angles(i)), -sin(angles(i)), &
                                        sin(angles(i)), cos(angles(i))], [n, n])
                else
                    a = angles(i) * reshape([-1.0_rp, 1.0_rp, &
                                             1.0_rp, -1.0_rp], [n, n])
                    expected = 0.5_rp * (1.0_rp + exp(-2.0_rp * angles(i)) * reshape( &
                        [1.0_rp, -1.0_rp, &
                         -1.0_rp, 1.0_rp], [n, n]))
                end if
                case_name = trim(case_names(i))//" angle of the "// &
                            trim(kind_names(j))//" matrix"

                ! call routine and determine if dimensions and values of resulting
                ! matrix match
                exp_a = matrix_exponential(a, settings, error)
                if (error /= 0) then
                    write(stderr, *) "test_matrix_exponential failed: Produced "// &
                        "error for "//case_name//"."
                    test_matrix_exponential = .false.
                end if
                if (size(exp_a, 1) /= n .or. size(exp_a, 2) /= n) then
                    write(stderr, *) "test_matrix_exponential failed: Incorrect "// &
                        "matrix dimensions for "//case_name//"."
                    test_matrix_exponential = .false.
                    cycle
                end if
                if (.not. is_at_most(norm2(exp_a - expected), tol)) then
                    write(stderr, *) "test_matrix_exponential failed: Incorrect "// &
                        "matrix values for "//case_name//"."
                    test_matrix_exponential = .false.
                end if
            end do
        end do

        ! call routine for matrices whose norm is not finite, for which no scale factor
        ! exists, and determine if an error is returned with an error message
        call setup_error_logging(settings, context)
        do i = 1, size(non_finite_names)
            a = 0.0_rp
            select case (i)
            case (1)
                a(1, 2) = ieee_value(1.0_rp, ieee_quiet_nan)
            case (2)
                a(1, 2) = ieee_value(1.0_rp, ieee_positive_inf)
            case (3)
                a(1, 2) = huge(1.0_rp)
            end select
            a(2, 1) = -a(1, 2)
            context%log_message = ""
            exp_a = matrix_exponential(a, settings, error)
            if (error /= 1) then
                write(stderr, *) "test_matrix_exponential failed: No error "// &
                    "returned for a matrix with "//trim(non_finite_names(i))//"."
                test_matrix_exponential = .false.
            end if
            if (len_trim(context%log_message) == 0) then
                write(stderr, *) "test_matrix_exponential failed: No error message "// &
                    "printed for a matrix with "//trim(non_finite_names(i))//"."
                test_matrix_exponential = .false.
            end if
        end do

    end function test_matrix_exponential

    logical(c_bool) function test_orbital_energy_scale() bind(C)
        !
        ! this function tests the function which returns the factor between orbital
        ! energy differences and eigenvalues of the static part of the Hessian
        !
        use otr_common, only: orbital_energy_scale
        use otr_common_test_reference, only: shell_names

        real(rp), parameter :: expected(2) = [4.0_rp, 2.0_rp]
        integer(ip) :: i_shell

        ! assume tests pass
        test_orbital_energy_scale = .true.

        ! call function and determine if the factor is 4 for closed and 2 for open
        ! shells
        do i_shell = 1, 2
            if (.not. is_close(orbital_energy_scale(i_shell), expected(i_shell), &
                               0.0_rp)) then
                write(stderr, *) "test_orbital_energy_scale failed: Returned "// &
                    "factor wrong for the "//trim(shell_names(i_shell))//" case."
                test_orbital_energy_scale = .false.
            end if
        end do

    end function test_orbital_energy_scale

    logical(c_bool) function test_positive_definite_divisors() bind(C)
        !
        ! this function tests the function which returns the divisors of the
        ! positive-definite preconditioner
        !
        use otr_common, only: positive_definite_divisors, min_orbital_energy_diff
        use otr_common_test_reference, only: shell_names

        real(rp) :: eigval_pairs(5), expected(5), floor_val
        integer(ip) :: i_shell

        ! assume tests pass
        test_positive_definite_divisors = .true.

        do i_shell = 1, 2
            ! eigenvalue of the smallest orbital energy difference, the eigenvalues
            ! being 4 times the differences for closed and 2 times for open shells
            floor_val = merge(4.0_rp, 2.0_rp, i_shell == 1) * min_orbital_energy_diff

            ! initialize eigenvalue pairs with magnitudes above and below the floor
            ! with both signs and a vanishing one
            eigval_pairs = [2.0_rp * floor_val, -2.0_rp * floor_val, &
                            0.5_rp * floor_val, -0.5_rp * floor_val, 0.0_rp]

            ! the magnitudes are returned unless they lie below the floor, in which
            ! case they are replaced by it
            expected = [2.0_rp * floor_val, 2.0_rp * floor_val, floor_val, floor_val, &
                        floor_val]

            ! call function and determine if the divisors are correct
            if (.not. all(is_close(positive_definite_divisors(eigval_pairs, i_shell), &
                                   expected))) then
                write(stderr, *) "test_positive_definite_divisors failed: Returned "// &
                    "divisors wrong for the "//trim(shell_names(i_shell))//" case."
                test_positive_definite_divisors = .false.
            end if
        end do

    end function test_positive_definite_divisors

    logical(c_bool) function test_channel_rows() bind(C)
        !
        ! this function tests the function which returns the first and last row of
        ! every particle channel in a column stacking the channels one after another
        !
        use otr_common, only: channel_rows

        integer(ip) :: rows(2, 3)

        ! assume tests pass
        test_channel_rows = .true.

        ! call function for channels of different lengths, including an empty one, and
        ! determine if the channels follow each other without gaps
        rows = channel_rows([4_ip, 0_ip, 3_ip])
        if (any(rows /= reshape([1_ip, 4_ip, &
                                 5_ip, 4_ip, &
                                 5_ip, 7_ip], [2, 3]))) then
            write(stderr, *) "test_channel_rows failed: Incorrect rows."
            test_channel_rows = .false.
        end if

    end function test_channel_rows

end module otr_common_unit_tests
