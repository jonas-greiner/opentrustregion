! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_oao

    use opentrustregion_core, only: rp, ip
    use otr_common, only: orbital_basis_settings_type, orbital_basis_type

    implicit none

    type, extends(orbital_basis_settings_type) :: oao_settings_type
    end type

    type(oao_settings_type), parameter :: default_oao_settings = oao_settings_type()

    ! warning for settings that were not initialized
    character(len=*), parameter :: oao_settings_uninitialized_warning_msg = &
        "OAO settings were not initialized. All OAO settings are set to default values"

    ! error origin of the OAO extension, with which its factory and object tag the
    ! errors they detect themselves
    integer(ip), parameter :: error_oao = 5200

    ! width of the square tiles in which matrices are combined with their transpose,
    ! whose 64 x 64 elements (32 KB) stay in the first-level cache of current
    ! processors while the elements across columns are accessed
    integer(ip), parameter :: transpose_tile = 64

    ! number of squarings between the exponentials of the exponential sum, whose
    ! exponents then have the ratio 2^3 = 8, since a smaller ratio needs more terms for
    ! an accuracy a preconditioner gains little from
    integer(ip), parameter :: n_exponent_squarings = 3

    ! orbitals parameterized in the OAO basis, which points to the density matrix of
    ! the caller, which it updates in place, and holds the virtual-virtual minus the
    ! occupied-occupied part of the Fock matrix, (I-D)F(I-D) - DFD, as fock_static,
    ! from which the static part of the Hessian is built, together with its
    ! eigendecomposition or the exponential sum replacing its inverse
    type, extends(orbital_basis_type) :: oao_type
        real(rp), allocatable :: s_inv_sqrt(:, :), dm_oao(:, :, :), &
                                 fock_static(:, :, :), hess_eigvecs(:, :, :), &
                                 hess_eigvals(:, :), exponentials(:, :, :, :), &
                                 exponents(:), exponential_weights(:)
        real(rp) :: exponential_constant, lowest_energy_diff
    contains
        procedure :: update_orbs => update_orbs_oao
        procedure :: obj_func => obj_func_oao
        procedure :: hess_x => hess_x_oao
        procedure :: project => project_oao
        procedure :: get_extra_trial_vectors => get_extra_trial_vectors_oao
        procedure :: rotate_orbitals => rotate_orbitals_oao
        procedure :: calculate_grad_h_diag => calculate_grad_h_diag_oao
        procedure :: refresh_hess_eigen => refresh_hess_eigen_oao
        procedure :: rotate_to_hess_eigenbasis => rotate_to_hess_eigenbasis_oao
        procedure :: rotate_from_hess_eigenbasis => rotate_from_hess_eigenbasis_oao
        procedure :: get_hess_eigval_pairs => get_hess_eigval_pairs_oao
        procedure :: apply_static_inverse => apply_static_inverse_oao
        procedure :: build_exponential_sum
        procedure :: level_shifted_weights
        procedure :: exponential_sum_x
    end type

    ! define module procedures for different spin cases
    interface oao_factory
        module procedure oao_factory_cs, oao_factory_os
    end interface

contains

    subroutine oao_factory_cs(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                              update_orbs_oao_funptr, obj_func_oao_funptr, &
                              solver_settings, solver_state, error, settings)
        !
        ! this function returns the OAO orbital updating function and objective
        ! function for the closed-shell case and wires the solver settings with a new
        ! OAO object, which they own, whose preconditioners, projection and extra trial
        ! vectors the solver then uses and which reads the state of the solver from the
        ! record the host also passes to the solver; the density matrix is updated in
        ! place, so it has to outlive the calculation; without a density matrix
        ! evaluating function, the orbital updating function, objective function and
        ! Hessian linear transformation of the object return an error when called, so
        ! that only the density QN factory can build on it
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: evaluate_dm_cs_type, evaluate_dm_os_type, &
                              extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        real(rp), pointer, contiguous :: dm_ao_3d(:, :, :)
        procedure(evaluate_dm_os_type), pointer :: evaluate_dm_os

        ! call common setup with the density matrix of the caller as the only particle
        ! channel, keeping its shape for the sanity check, and the closed-shell density
        ! matrix evaluating function
        dm_ao_3d(1:size(dm_ao, 1), 1:size(dm_ao, 2), 1:1) => dm_ao
        evaluate_dm_os => null()
        call oao_factory_common(dm_ao_3d, ao_overlap, n_particle, n_ao, &
                                evaluate_dm_cs, evaluate_dm_os, &
                                update_orbs_oao_funptr, obj_func_oao_funptr, &
                                solver_settings, solver_state, error, settings)

    end subroutine oao_factory_cs

    subroutine oao_factory_os(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_os, &
                              update_orbs_oao_funptr, obj_func_oao_funptr, &
                              solver_settings, solver_state, error, settings)
        !
        ! this function returns the OAO orbital updating function and objective
        ! function for the open-shell case and wires the solver settings with a new OAO
        ! object, which they own, whose preconditioners, projection and extra trial
        ! vectors the solver then uses and which reads the state of the solver from the
        ! record the host also passes to the solver; the density matrix is updated in
        ! place, so it has to outlive the calculation; without a density matrix
        ! evaluating function, the orbital updating function, objective function and
        ! Hessian linear transformation of the object return an error when called, so
        ! that only the density QN factory can build on it
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: evaluate_dm_cs_type, evaluate_dm_os_type, &
                              extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        procedure(evaluate_dm_cs_type), pointer :: evaluate_dm_cs

        ! call common setup with the open-shell density matrix evaluating function
        evaluate_dm_cs => null()
        call oao_factory_common(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                                evaluate_dm_os, update_orbs_oao_funptr, &
                                obj_func_oao_funptr, solver_settings, solver_state, &
                                error, settings)

    end subroutine oao_factory_os

    subroutine oao_factory_common(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                                  evaluate_dm_os, update_orbs_oao_funptr, &
                                  obj_func_oao_funptr, solver_settings, solver_state, &
                                  error, settings)
        !
        ! this subroutine sets up a new OAO object with the density matrix evaluating
        ! function of either shell, if one is given, wires the solver settings with it
        ! and returns its orbital updating function and objective function
        !
        use opentrustregion_core, only: verbosity_warning, obj_func_type, &
                                        update_orbs_type, solver_state_type, &
                                        add_error_origin
        use otr_common, only: &
            extension_type, provided_roles_type, compute_sqrt_and_inv_sqrt, &
            update_orbs_callback, obj_func_callback, evaluate_dm_missing_warning_msg, &
            evaluate_dm_cs_type, evaluate_dm_os_type, extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        type(oao_settings_type) :: local_settings
        class(extension_type), allocatable, target :: object
        real(rp), allocatable :: s_sqrt(:, :)

        ! initialize error flag and the returned functions
        error = 0
        update_orbs_oao_funptr => null()
        obj_func_oao_funptr => null()

        ! work on a copy of the given settings or, without any, of the default settings
        if (present(settings)) then
            local_settings = settings
        else
            local_settings = default_oao_settings
        end if

        ! perform sanity check
        call oao_sanity_check(local_settings, shape(dm_ao, kind=ip), &
                              shape(ao_overlap, kind=ip), n_particle, n_ao, error)
        call add_error_origin(error, error_oao, local_settings)
        if (error /= 0) return

        ! without a density matrix evaluating function, the roles which need one are
        ! not available
        if (.not. (associated(evaluate_dm_cs) .or. associated(evaluate_dm_os))) &
            call local_settings%log(evaluate_dm_missing_warning_msg, verbosity_warning)

        ! set up the object, which performs every role itself, in place, for the
        ! density matrix of the caller, which it points to
        allocate(oao_type :: object)
        select type (object)
        type is (oao_type)
            object%provides = provided_roles_type( &
                update_orbs=.true., obj_func=.true., hess_x=.true., precond=.true., &
                precond_pd=.true., project=.true., get_extra_trial_vectors=.true.)
            object%error_origin = error_oao
            object%settings = local_settings%orbital_basis_settings_type
            object%evaluate_dm_cs => evaluate_dm_cs
            object%evaluate_dm_os => evaluate_dm_os

            ! number of particles, atomic orbitals and non-redundant parameters
            object%n_particle = n_particle
            object%n_ao = n_ao
            object%n_param = n_particle * n_ao * (n_ao - 1) / 2

            ! get square root and inverse square root of AO overlap matrix, of which
            ! the object keeps only the latter
            call compute_sqrt_and_inv_sqrt(ao_overlap, s_sqrt, object%s_inv_sqrt, &
                                           object%settings, error)
            call add_error_origin(error, error_oao, local_settings)
            if (error /= 0) return

            ! starting density matrix, also in the orthogonalized AO basis
            object%dm_ao => dm_ao
            object%dm_oao = dm_ao
            call symmetric_transformation(s_sqrt, object%dm_oao)
            deallocate(s_sqrt)

            ! allocate the virtual-virtual minus the occupied-occupied part of the Fock
            ! matrix, from which the static part of the Hessian is built, the gradient
            ! and the Hessian diagonal, and, for the exact eigendecomposition of the
            ! static part, its eigenvectors and eigenvalues, so that objects built on
            ! the OAO object can point to them
            allocate(object%fock_static(n_ao, n_ao, n_particle), &
                     object%grad(object%n_param), object%h_diag(object%n_param))
            if (object%settings%static_hess_eigen == "exact") &
                allocate(object%hess_eigvecs(n_ao, n_ao, n_particle), &
                         object%hess_eigvals(n_ao, n_particle))
        end select

        ! wire the solver settings with the object, which reads the record of the state
        ! and saves the host's callback functions and host contexts, and let the
        ! settings own it
        call solver_settings%wire(object, solver_state, local_settings, error)
        call add_error_origin(error, error_oao, local_settings)
        if (error /= 0) return

        ! get the orbital updating function and the objective function of the object
        update_orbs_oao_funptr => update_orbs_callback
        obj_func_oao_funptr => obj_func_callback

    end subroutine oao_factory_common

    subroutine oao_sanity_check(settings, dm_ao_shape, ao_overlap_shape, n_particle, &
                                n_ao, error)
        !
        ! this subroutine performs a sanity check for OAO input parameters
        !
        use opentrustregion_core, only: verbosity_error
        use otr_common, only: check_static_hess_eigen

        type(oao_settings_type), intent(inout) :: settings
        integer(ip), intent(in) :: dm_ao_shape(3), ao_overlap_shape(2), n_particle, n_ao
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        ! check that there are at least two AOs, since a single AO leaves no orbital
        ! rotation
        if (n_ao < 2) then
            call settings%log("Number of AOs should be larger than 1, since a "// &
                              "single AO leaves no orbital rotation.", &
                              verbosity_error, .true.)
            error = 1
            return
        end if

        ! check that there is one particle channel for the closed-shell and two for the
        ! open-shell case
        if (n_particle < 1 .or. n_particle > 2) then
            call settings%log("Number of particles should be 1 or 2.", &
                              verbosity_error, .true.)
            error = 1
            return
        end if

        ! check that the elements of the matrices in the AO basis of all particle
        ! channels, which bound every number of parameters and every dimension of the
        ! arrays, can be counted with the integers of the library, compared as reals,
        ! which cannot overflow
        if (real(n_particle, kind=rp) * real(n_ao, kind=rp)**2 > &
            real(huge(1_ip), kind=rp)) then
            call settings%log("Number of AOs too large for the integers of the "// &
                              "library, so rebuild with 64-bit integers "// &
                              "(INTEGER_SIZE=8).", verbosity_error, .true.)
            error = 1
            return
        end if

        ! check that the arrays have the given dimensions
        if (any(dm_ao_shape /= [n_ao, n_ao, n_particle]) .or. &
            any(ao_overlap_shape /= [n_ao, n_ao])) then
            call settings%log("Shapes of density matrix and AO overlap matrix "// &
                              "should match the given dimensions.", verbosity_error, &
                              .true.)
            error = 1
            return
        end if

        ! convert the option for the static part of the Hessian to lowercase and check
        ! it, by default a sum of exponentials which replaces the inverse of the static
        ! part and needs no eigendecomposition, since the exact eigendecomposition is
        ! dense and would prevent the sparsity the OAO basis is meant for, while the
        ! diagonal approximation needs several times as many micro-iterations
        call check_static_hess_eigen( &
            settings, [character(len=15) :: "exponential_sum", "diagonal", "exact"], &
            error)

    end subroutine oao_sanity_check

    function obj_func_oao(self, kappa, error, context) result(energy)
        !
        ! this function defines the energy evaluation in the OAO basis
        !
        use opentrustregion_core, only: add_error_origin
        use otr_common, only: invoke_evaluate_dm_cs, invoke_evaluate_dm_os, &
                              max_orbital_rotation
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: energy

        real(rp), allocatable :: rot_dm_ao(:, :, :)

        ! initialize energy in case of error
        energy = 0.0_rp

        ! the energy needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! a step which rotates a pair of orbitals by more than pi / 4 is rejected by an
        ! infinite energy without evaluating it
        if (any(abs(kappa) > max_orbital_rotation)) then
            energy = ieee_value(energy, ieee_positive_inf)
            return
        end if

        ! get rotated density matrix in AO basis
        allocate(rot_dm_ao(self%n_ao, self%n_ao, self%n_particle))
        call rotate_dm_ao(kappa, self%dm_oao, self%s_inv_sqrt, rot_dm_ao, &
                          self%settings, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! calculate the mean-field energy
        if (associated(self%evaluate_dm_cs)) then
            call invoke_evaluate_dm_cs(self%evaluate_dm_cs, rot_dm_ao(:, :, 1), &
                                       energy, self%settings, self%error_origin, error)
        else
            call invoke_evaluate_dm_os(self%evaluate_dm_os, rot_dm_ao, energy, &
                                       self%settings, self%error_origin, error)
        end if
        if (error /= 0) return

    end function obj_func_oao

    subroutine update_orbs_oao(self, kappa, func, grad, h_diag, hess_x_funptr, error, &
                               context)
        !
        ! this function defines the energy, gradient, and Hessian diagonal evaluation
        ! and the Hessian linear transformation in the OAO basis
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common, only: hess_x_callback, invoke_evaluate_dm_cs, &
                              invoke_evaluate_dm_os

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle
        real(rp), allocatable :: fock_ao(:, :, :)

        ! initialize error flag
        error = 0

        ! the evaluation needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! evaluate at the rotated orbitals, or at the current ones if these have not
        ! been evaluated yet or their response is stale
        if ((sum(abs(kappa)) > 0.0_rp) .or. self%evaluation_stale .or. &
            self%response_stale) then
            ! number of AOs
            n_ao = self%n_ao

            ! number of particles
            n_particle = self%n_particle

            ! rotate orbitals, which have not been evaluated until this succeeds
            self%evaluation_stale = .true.
            call self%rotate_orbitals(kappa, error)
            if (error /= 0) return

            ! get energy, Fock matrix, and response function
            allocate(fock_ao(n_ao, n_ao, n_particle))
            if (associated(self%evaluate_dm_cs)) then
                call invoke_evaluate_dm_cs(self%evaluate_dm_cs, self%dm_ao(:, :, 1), &
                                           self%energy, self%settings, &
                                           self%error_origin, error, fock_ao(:, :, 1), &
                                           self%get_response_cs)
            else
                call invoke_evaluate_dm_os( &
                    self%evaluate_dm_os, self%dm_ao, self%energy, self%settings, &
                    self%error_origin, error, fock_ao, self%get_response_os)
            end if
            if (error /= 0) then
                deallocate(fock_ao)
                return
            end if

            ! calculate gradient, Hessian diagonal and static part of the Hessian from
            ! the Fock matrix, transformed to the OAO basis in place
            call symmetric_transformation(self%s_inv_sqrt, fock_ao)
            call self%calculate_grad_h_diag(fock_ao)
            deallocate(fock_ao)

            ! the rotated density matrix and its response have been evaluated
            self%evaluation_stale = .false.
            self%response_stale = .false.
        end if

        ! set outputs
        func = self%energy
        grad = self%grad
        h_diag = self%h_diag
        hess_x_funptr => hess_x_callback

    end subroutine update_orbs_oao

    subroutine hess_x_oao(self, x, hess_x, error, context)
        !
        ! this function defines the Hessian linear transformation in the OAO basis, the
        ! static part from the virtual-virtual minus the occupied-occupied part of the
        ! Fock matrix together with the response of the Fock matrix to the density
        ! matrix response to the trial vector, projected onto the occupied-virtual and
        ! virtual-occupied subspace
        !
        use otr_common, only: invoke_get_response_cs, invoke_get_response_os, &
                              orbital_energy_scale

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle, n_param
        real(rp) :: scale
        real(rp), allocatable :: x_full(:, :, :), dm_response(:, :, :), &
                                 fock_response(:, :, :), hess_x_full(:, :, :)

        ! initialize error flag
        error = 0

        ! the response part needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! number of AOs
        n_ao = self%n_ao

        ! number of particles
        n_particle = self%n_particle

        ! number of parameters
        n_param = self%n_param

        ! rebuild the response if the density was moved without it being updated, since
        ! the static and response parts would otherwise refer to different points
        if (self%response_stale) then
            call self%refresh_response(error)
            if (error /= 0) return
        end if

        ! unpack trial vector
        x_full = unpack_asymm(x, n_particle, n_ao)

        ! get static part
        hess_x_full = hess_x_static_oao(x_full, self%fock_static)

        ! get density matrix response to trial vector
        dm_response = project_symm(x_full, self%dm_oao)
        deallocate(x_full)

        ! transform density matrix from OAO basis to AO basis
        call symmetric_transformation(self%s_inv_sqrt, dm_response)

        ! get response of Fock matrix to density matrix response
        allocate(fock_response(n_ao, n_ao, n_particle))
        if (associated(self%get_response_os)) then
            call invoke_get_response_os(self%get_response_os, dm_response, &
                                        fock_response, self%settings, &
                                        self%error_origin, error)
        else
            call invoke_get_response_cs(self%get_response_cs, dm_response(:, :, 1), &
                                        fock_response(:, :, 1), self%settings, &
                                        self%error_origin, error)
        end if
        if (error /= 0) return

        ! transform Fock response to OAO basis
        call symmetric_transformation(self%s_inv_sqrt, fock_response)

        ! project the combined static and response contributions onto the
        ! occupied-virtual and virtual-occupied subspace; the static part is already
        ! confined to that subspace in exact arithmetic, but the projection on the full
        ! Hessian linear transformation is free since the Fock response has to be
        ! projected anyways and the full projection can prevent some numerical leakage
        ! into the redundant subspace, and pack and scale the Hessian linear
        ! transformation
        scale = orbital_energy_scale(self%n_particle)
        hess_x = pack_add_transpose(project_ov( &
            hess_x_full + fock_response, self%dm_oao), scale, -scale, self%n_param)
        deallocate(fock_response, hess_x_full)

    end subroutine hess_x_oao

    subroutine project_oao(self, vector, error, context)
        !
        ! this subroutine discards the redundant occupied-occupied and virtual-virtual
        ! rotations from a vector describing an orbital rotation in-place, retaining
        ! only its occupied-virtual and virtual-occupied contributions, and then
        ! applies the host's projection saved in the level of the object it receives as
        ! context, if the host set one
        !
        use otr_common, only: extension_level_type, extension_level

        class(oao_type), intent(inout) :: self
        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level
        real(rp), allocatable :: vector_full(:, :, :)

        ! initialize error flag
        error = 0

        ! unpack vector
        vector_full = unpack_asymm(vector, self%n_particle, self%n_ao)

        ! project vector onto occupied-virtual and virtual-occupied subspace and pack it
        vector = pack_add_transpose(project_ov(vector_full, self%dm_oao), 1.0_rp, &
                                    -1.0_rp, size(vector, kind=ip))
        deallocate(vector_full)

        ! apply the host's projection (e.g. onto the rotations a symmetry allows) last,
        ! so that its constraints hold exactly; the result lies in both subspaces where
        ! the two projections commute, as a symmetry projection does with this one for
        ! a density matrix of that symmetry
        level => extension_level(context)
        if (associated(level%host%project)) &
            call level%host%project(vector, error, level%host%context)

    end subroutine project_oao

    subroutine rotate_orbitals_oao(self, kappa, error)
        !
        ! this subroutine moves the current orbitals by the orbital rotation kappa,
        ! updating the density matrix in the AO and in the OAO basis
        !
        use opentrustregion_core, only: add_error_origin

        class(oao_type), intent(inout) :: self
        real(rp), intent(in) :: kappa(:)
        integer(ip), intent(out) :: error

        real(rp), allocatable :: rot_dm_ao(:, :, :), rot_dm_oao(:, :, :)

        ! rotate density matrix
        allocate(rot_dm_ao, mold=self%dm_ao)
        allocate(rot_dm_oao, mold=self%dm_oao)
        call rotate_dm_ao(kappa, self%dm_oao, self%s_inv_sqrt, rot_dm_ao, &
                          self%settings, error, rot_dm_oao)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return
        self%dm_ao = rot_dm_ao
        self%dm_oao = rot_dm_oao

        ! the density was moved but the response was not rebuilt
        self%response_stale = .true.

    end subroutine rotate_orbitals_oao

    subroutine calculate_grad_h_diag_oao(self, fock)
        !
        ! this subroutine calculates the gradient, Hessian diagonal and static part of
        ! the Hessian at the current density from its Fock matrix in the OAO basis,
        ! storing the static part as the virtual-virtual minus the occupied-occupied
        ! part of the Fock matrix
        !
        class(oao_type), intent(inout) :: self
        real(rp), intent(in) :: fock(:, :, :)

        integer(ip) :: n_ao, n_particle, i, j, k, idx
        real(rp), allocatable :: dm_fock_oao(:, :), fock_dm_oao(:, :), fock_oo(:, :), &
                                 fock_ov(:, :, :), fock_vo(:, :, :), grad_full(:, :, :)
        external :: dgemm

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! get contributions to Fock matrix based on occupancies
        allocate(dm_fock_oao(n_ao, n_ao), fock_dm_oao(n_ao, n_ao), &
                 fock_oo(n_ao, n_ao), fock_ov(n_ao, n_ao, n_particle), &
                 fock_vo(n_ao, n_ao, n_particle))
        do i = 1, n_particle
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%dm_oao(:, :, i), n_ao, &
                       fock(:, :, i), n_ao, 0.0_rp, dm_fock_oao, n_ao)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_fock_oao, n_ao, &
                       self%dm_oao(:, :, i), n_ao, 0.0_rp, fock_oo, n_ao)  ! DFD
            fock_ov(:, :, i) = dm_fock_oao - fock_oo  ! DF(I-D)
            fock_vo(:, :, i) = transpose(fock_ov(:, :, i))  ! (I_D)FD
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, fock(:, :, i), n_ao, &
                       self%dm_oao(:, :, i), n_ao, 0.0_rp, fock_dm_oao, n_ao)

            ! the virtual-virtual minus the occupied-occupied part (I-D)F(I-D) - DFD,
            ! in which DFD cancels
            self%fock_static(:, :, i) = fock(:, :, i) - dm_fock_oao - fock_dm_oao
        end do
        deallocate(dm_fock_oao, fock_dm_oao, fock_oo)

        ! construct gradient
        if (n_particle == 1) then
            grad_full = 4.0_rp * (fock_ov - fock_vo)
        else
            grad_full = 2.0_rp * (fock_ov - fock_vo)
        end if
        deallocate(fock_ov, fock_vo)

        ! pack gradient
        self%grad = pack_asymm(grad_full, self%n_param)

        ! construct Hessian diagonal
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    self%h_diag(idx) = self%fock_static(i, i, k) + &
                                       self%fock_static(j, j, k)
                    idx = idx + 1
                end do
            end do
        end do
        if (n_particle == 1) then
            self%h_diag = 4.0_rp * self%h_diag
        else
            self%h_diag = 2.0_rp * self%h_diag
        end if

        ! the static Hessian part was just rebuilt, so any cached eigendecomposition of
        ! it is now stale
        self%hess_eigen_stale = .true.

    end subroutine calculate_grad_h_diag_oao

    subroutine refresh_hess_eigen_oao(self, error)
        !
        ! this subroutine diagonalizes the static part of the Hessian for each particle
        ! channel if it has changed since it was last diagonalized and caches the
        ! eigenvectors and eigenvalues in the arrays the factory allocates for them;
        ! this operator is symmetric and, since the occupied-occupied/virtual-virtual
        ! blocks of the Fock matrix are sandwiched between the (idempotent) density
        ! matrix and its complement, its eigenspaces coincide with the occupied and
        ! virtual subspaces even though occupied-occupied and virtual-virtual parts of
        ! the Fock matrix are not individually diagonal in the OAO basis; the diagonal
        ! approximation of the static part needs no eigendecomposition, since its
        ! eigenbasis is the OAO basis, while the exponential sum is built instead of
        ! one
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin

        class(oao_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        integer(ip) :: n_ao, n_particle, i, lwork, liwork, info, iwork_query(1)
        real(rp) :: work_query(1)
        real(rp), allocatable :: a(:, :), work(:)
        integer(ip), allocatable :: iwork(:)
        character(len=300) :: msg
        external :: dsyevd

        ! initialize error flag
        error = 0

        ! nothing to do for the diagonal approximation or if the cached
        ! eigendecomposition is up to date
        if (self%settings%static_hess_eigen == "diagonal" .or. &
            .not. self%hess_eigen_stale) return

        ! build the exponential sum in place of the eigendecomposition
        if (self%settings%static_hess_eigen == "exponential_sum") then
            call self%build_exponential_sum(error)
            call add_error_origin(error, self%error_origin, self%settings)
            if (error == 0) self%hess_eigen_stale = .false.
            return
        end if

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        allocate(a(n_ao, n_ao))
        do i = 1, n_particle
            ! form the static part for this particle channel, dsyevd overwrites it
            a = self%fock_static(:, :, i)

            ! query optimal workspace sizes of LAPACK's divide-and-conquer solver,
            ! whose eigenvector computation, unlike that of the QR algorithm, is built
            ! on threaded level 3 BLAS
            call dsyevd("V", "U", n_ao, a, n_ao, self%hess_eigvals(:, i), work_query, &
                        -1_ip, iwork_query, -1_ip, info)
            lwork = int(work_query(1), kind=ip)
            liwork = iwork_query(1)
            allocate(work(lwork), iwork(liwork))

            ! perform eigendecomposition
            call dsyevd("V", "U", n_ao, a, n_ao, self%hess_eigvals(:, i), work, lwork, &
                        iwork, liwork, info)
            deallocate(work, iwork)

            ! check for successful execution
            if (info /= 0) then
                write(msg, '(A, I0)') "Eigendecomposition of static Hessian part "// &
                    "failed: Error in DSYEVD, info = ", info
                call self%settings%log(msg, verbosity_error, .true.)
                error = 1
                call add_error_origin(error, self%error_origin, self%settings)
                deallocate(a)
                return
            end if

            self%hess_eigvecs(:, :, i) = a
        end do
        deallocate(a)

        ! the cached eigendecomposition now matches the current static Hessian part
        self%hess_eigen_stale = .false.

    end subroutine refresh_hess_eigen_oao

    function rotate_to_hess_eigenbasis_oao(self, vector) result(rotated)
        !
        ! this function rotates a packed antisymmetric orbital-rotation vector into the
        ! eigenbasis of the cached static Hessian part, one particle channel at a time,
        ! and returns it unchanged for the diagonal approximation of the static part,
        ! whose eigenbasis is the OAO basis, and for the exponential sum, which is
        ! applied in it
        !
        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        integer(ip) :: i
        real(rp), allocatable :: full(:, :, :), rotated_full(:, :, :)

        ! the diagonal approximation is diagonal in the OAO basis and the exponential
        ! sum applied in it
        if (self%settings%static_hess_eigen == "diagonal" .or. &
            self%settings%static_hess_eigen == "exponential_sum") then
            rotated = vector
            return
        end if

        ! unpack vector
        full = unpack_asymm(vector, self%n_particle, self%n_ao)

        ! rotate each particle channel by the cached eigenvectors U, forming the upper
        ! triangle of U^T X U
        allocate(rotated_full, mold=full)
        do i = 1, self%n_particle
            call congruence_upper("T", self%hess_eigvecs(:, :, i), full(:, :, i), &
                                  1.0_rp, 0.0_rp, rotated_full(:, :, i))
        end do
        deallocate(full)

        ! pack vector
        rotated = pack_asymm(rotated_full, self%n_param)
        deallocate(rotated_full)

    end function rotate_to_hess_eigenbasis_oao

    function rotate_from_hess_eigenbasis_oao(self, vector) result(rotated)
        !
        ! this function rotates a packed antisymmetric orbital-rotation vector out of
        ! the eigenbasis of the cached static Hessian part, one particle channel at a
        ! time, and, for the diagonal approximation of the static part, whose
        ! eigenbasis is the OAO basis, projects it onto the occupied-virtual and
        ! virtual-occupied subspace instead, which the exponential sum, for which the
        ! vector is returned unchanged, never leaves
        !
        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        integer(ip) :: i
        real(rp), allocatable :: full(:, :, :), rotated_full(:, :, :)

        ! the exponentials commute with the density matrix, so that the exponential sum
        ! introduces no redundant rotations
        if (self%settings%static_hess_eigen == "exponential_sum") then
            rotated = vector
            return
        end if

        ! unpack vector
        full = unpack_asymm(vector, self%n_particle, self%n_ao)

        ! the diagonal approximation scales every OAO pair on its own, and the OAOs,
        ! unlike the exact eigenvectors, are neither occupied nor virtual, so the
        ! redundant rotations this introduces are discarded
        if (self%settings%static_hess_eigen == "diagonal") then
            rotated = pack_add_transpose(project_ov(full, self%dm_oao), 1.0_rp, &
                                         -1.0_rp, self%n_param)
            deallocate(full)
            return
        end if

        ! rotate each particle channel by the cached eigenvectors U, forming the upper
        ! triangle of U X U^T
        allocate(rotated_full, mold=full)
        do i = 1, self%n_particle
            call congruence_upper("N", self%hess_eigvecs(:, :, i), full(:, :, i), &
                                  1.0_rp, 0.0_rp, rotated_full(:, :, i))
        end do
        deallocate(full)

        ! pack vector
        rotated = pack_asymm(rotated_full, self%n_param)
        deallocate(rotated_full)

    end function rotate_from_hess_eigenbasis_oao

    function get_hess_eigval_pairs_oao(self) result(eigval_pairs)
        !
        ! this function returns the pairwise sums of the cached static-Hessian-part
        ! eigenvalues, packed in the same order as h_diag, or h_diag itself for the
        ! diagonal approximation of the static part and for the exponential sum, with
        ! which only the extra trial vectors use eigenvalues, those of this
        ! approximation
        !
        class(oao_type), intent(in) :: self
        real(rp), allocatable :: eigval_pairs(:)

        integer(ip) :: n_ao, n_particle, i, j, k, idx

        ! the diagonal approximation, which the exponential sum also uses here, is its
        ! own eigenvalues
        if (self%settings%static_hess_eigen == "diagonal" .or. &
            self%settings%static_hess_eigen == "exponential_sum") then
            eigval_pairs = self%h_diag
            return
        end if

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! construct pairwise sums of eigenvalues
        allocate(eigval_pairs(self%n_param))
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    eigval_pairs(idx) = self%hess_eigvals(i, k) + &
                                        self%hess_eigvals(j, k)
                    idx = idx + 1
                end do
            end do
        end do
        if (n_particle == 1) then
            eigval_pairs = 4.0_rp * eigval_pairs
        else
            eigval_pairs = 2.0_rp * eigval_pairs
        end if

    end function get_hess_eigval_pairs_oao

    subroutine get_extra_trial_vectors_oao(self, trial_vectors, error, context)
        !
        ! this subroutine returns curvature-informed extra trial vectors for the
        ! solver's initial trial space: the orbital rotations between those
        ! occupied-virtual eigenvector pairs of the static Hessian part whose
        ! eigenvalue sums are most negative
        !
        class(oao_type), intent(inout) :: self
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle, i, j, k, idx
        real(rp), allocatable :: eigval_pairs(:), dm_eigvecs(:, :)
        logical, allocatable :: is_occupied(:, :)
        real(rp), external :: ddot
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! refresh the eigendecomposition if the static Hessian part has changed
        call self%refresh_hess_eigen(error)
        if (error /= 0) return

        ! determine which eigenvectors span the occupied space; the eigenspaces of the
        ! static Hessian part coincide with the occupied and virtual subspaces, so the
        ! density matrix expectation value of each eigenvector is either one or zero,
        ! while the eigenvectors of the diagonal approximation, the OAOs, which the
        ! exponential sum also uses here, are assigned to the subspace their density
        ! matrix expectation value is closer to
        allocate(is_occupied(n_ao, n_particle))
        if (self%settings%static_hess_eigen == "diagonal" .or. &
            self%settings%static_hess_eigen == "exponential_sum") then
            do k = 1, n_particle
                do i = 1, n_ao
                    is_occupied(i, k) = self%dm_oao(i, i, k) > 0.5_rp
                end do
            end do
        else
            allocate(dm_eigvecs(n_ao, n_ao))
            do k = 1, n_particle
                call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%dm_oao(:, :, k), &
                           n_ao, self%hess_eigvecs(:, :, k), n_ao, 0.0_rp, dm_eigvecs, &
                           n_ao)
                do i = 1, n_ao
                    is_occupied(i, k) = ddot(n_ao, self%hess_eigvecs(:, i, k), 1_ip, &
                                             dm_eigvecs(:, i), 1_ip) > 0.5_rp
                end do
            end do
            deallocate(dm_eigvecs)
        end if

        ! get pairwise sums of eigenvalues and exclude the redundant pairs, which are
        ! the ones whose two eigenvectors lie in the same subspace
        eigval_pairs = self%get_hess_eigval_pairs()
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    if (is_occupied(i, k) .eqv. is_occupied(j, k)) &
                        eigval_pairs(idx) = huge(1.0_rp)
                    idx = idx + 1
                end do
            end do
        end do
        deallocate(is_occupied)

        ! fill the requested slots with the rotations belonging to the most negative
        ! remaining eigenvalue pairs
        call self%fill_extra_trial_vectors(eigval_pairs, trial_vectors)

        ! discard the redundant rotations of the OAO pairs, which rotating the vectors
        ! out of the eigenbasis only does for the diagonal approximation
        if (self%settings%static_hess_eigen == "exponential_sum") then
            do i = 1, size(trial_vectors, 2, kind=ip)
                trial_vectors(:, i) = pack_add_transpose(project_ov( &
                    unpack_asymm(trial_vectors(:, i), n_particle, n_ao), self%dm_oao), &
                    1.0_rp, -1.0_rp, self%n_param)
            end do
        end if

    end subroutine get_extra_trial_vectors_oao

    function apply_static_inverse_oao(self, vector, level_shift) result(scaled)
        !
        ! this function applies the inverse of the static part of the Hessian,
        ! level-shifted or, without a level shift, in its positive-definite form, to a
        ! vector, in the OAO basis as the exponential sum, whose exponentials have to
        ! be up to date, and otherwise as every orbital basis in its eigenbasis
        !
        use otr_common, only: apply_static_inverse_orbital_basis

        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), intent(in), optional :: level_shift
        real(rp), allocatable :: scaled(:)

        if (self%settings%static_hess_eigen == "exponential_sum") then
            scaled = self%exponential_sum_x(vector, &
                                            self%level_shifted_weights(level_shift))
        else
            scaled = apply_static_inverse_orbital_basis(self, vector, level_shift)
        end if

    end function apply_static_inverse_oao

    subroutine build_exponential_sum(self, error)
        !
        ! this subroutine builds the exponential sum which replaces the inverse of the
        ! static part of the Hessian for the orbital energy differences x of the
        ! current density, with the constant c, the weights w_k, the exponents t_k and
        ! the lowest difference x_0 over all particle channels,
        !
        !     1 / (x - x_0) ~ c + sum_k w_k exp(-t_k (x - x_0))
        !
        ! from products with the density and Fock matrices alone: the extremal orbital
        ! energies of the occupied and the virtual space give the range of the
        ! differences, for which the exponents, weights and constant are chosen, and
        ! the exponentials exp(-t_k B) of every particle channel of
        !
        !     B = A - m (I - 2D) - x_0 / 2 I
        !
        ! the virtual-virtual minus the occupied-occupied part of the Fock matrix A
        ! shifted by the midpoint m of the gap of the channel and by x_0, so that its
        ! eigenvalues are not negative, those of the exponentials between zero and one,
        ! and the sum of those of an occupied and a virtual orbital is x - x_0; every
        ! exponential is a power of that with the smallest exponent
        !
        use otr_common, only: matrix_exponential

        class(oao_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        integer(ip) :: n_ao, n_occ, n_terms, i, j, k
        real(rp) :: occ_limits(2), virt_limits(2), largest_energy_diff
        real(rp), allocatable :: midpoints(:), shifted(:, :), temp(:, :)
        logical, allocatable :: has_params(:)
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs
        n_ao = self%n_ao

        ! range of the orbital energy differences over all particle channels and
        ! midpoint of the gap of every channel, from the extremal eigenvalues of the
        ! virtual-virtual minus the occupied-occupied part of the Fock matrix in the
        ! occupied space, minus the orbital energies, and in the virtual space; a
        ! channel without occupied or virtual orbitals has no rotations
        allocate(midpoints(self%n_particle), has_params(self%n_particle))
        self%lowest_energy_diff = huge(1.0_rp)
        largest_energy_diff = 0.0_rp
        do i = 1, self%n_particle
            n_occ = nint(sum([(self%dm_oao(j, j, i), j=1, n_ao)]), kind=ip)
            has_params(i) = n_occ > 0 .and. n_occ < n_ao
            if (.not. has_params(i)) cycle
            call get_extremal_eigvals(self%fock_static(:, :, i), self%dm_oao(:, :, i), &
                                      n_occ, .true., occ_limits, self%settings, error)
            if (error /= 0) return
            call get_extremal_eigvals(self%fock_static(:, :, i), self%dm_oao(:, :, i), &
                                      n_ao - n_occ, .false., virt_limits, &
                                      self%settings, error)
            if (error /= 0) return
            midpoints(i) = 0.5_rp * (virt_limits(1) - occ_limits(1))
            self%lowest_energy_diff = min(self%lowest_energy_diff, &
                                          occ_limits(1) + virt_limits(1))
            largest_energy_diff = max(largest_energy_diff, &
                                      occ_limits(2) + virt_limits(2))
        end do
        if (.not. any(has_params)) self%lowest_energy_diff = 0.0_rp

        ! exponents, weights and constant for the differences minus the level shift,
        ! which reach up to the largest difference without a level shift or, if the
        ! lowest difference is negative and bounds the level shift, up to the distance
        ! between the two
        call get_exponential_sum( &
            largest_energy_diff - min(self%lowest_energy_diff, 0.0_rp), &
            self%exponents, self%exponential_weights, self%exponential_constant)
        n_terms = size(self%exponents, kind=ip)

        ! form the exponentials of every particle channel, that with the smallest
        ! exponent by the Taylor expansion and the others by repeatedly squaring it;
        ! those of a channel without rotations are left zero
        if (allocated(self%exponentials)) deallocate(self%exponentials)
        allocate(self%exponentials(n_ao, n_ao, self%n_particle, n_terms))
        allocate(temp(n_ao, n_ao))
        self%exponentials = 0.0_rp
        do i = 1, self%n_particle
            if (.not. has_params(i)) cycle

            ! shift by the midpoint of the gap, with opposite signs in the occupied and
            ! the virtual space, and by half of the lowest difference
            shifted = self%fock_static(:, :, i) + &
                      2.0_rp * midpoints(i) * self%dm_oao(:, :, i)
            do j = 1, n_ao
                shifted(j, j) = shifted(j, j) - midpoints(i) - &
                                0.5_rp * self%lowest_energy_diff
            end do

            ! exponential with the smallest exponent
            shifted = matrix_exponential(-self%exponents(n_terms) * shifted, &
                                         self%settings, error)
            if (error /= 0) return
            self%exponentials(:, :, i, n_terms) = shifted

            ! every further exponential by squaring the one before
            do k = n_terms - 1, 1, -1
                do j = 1, n_exponent_squarings
                    call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, shifted, n_ao, &
                               shifted, n_ao, 0.0_rp, temp, n_ao)
                    shifted = temp
                end do
                self%exponentials(:, :, i, k) = shifted
            end do
        end do

    end subroutine build_exponential_sum

    function level_shifted_weights(self, level_shift) result(weights)
        !
        ! this function returns the weights of the constant and of every exponential of
        ! the exponential sum for the inverse of the static part of the Hessian with
        ! the given level shift, which only multiplies those of the exponentials by
        ! exp(t_k (mu - x_0)), with the level shift mu as an orbital energy and the
        ! lowest orbital energy difference x_0, or without one for its
        ! positive-definite form, the inverse without a level shift; the level shift is
        ! bounded by x_0, above which the inverse would be indefinite, so that all
        ! weights are positive and at most those of the sum itself and the inverse
        ! stays positive definite
        !
        use otr_common, only: orbital_energy_scale

        class(oao_type), intent(in) :: self
        real(rp), intent(in), optional :: level_shift
        real(rp), allocatable :: weights(:)

        real(rp) :: shell_scale, energy_shift

        ! scaling factor between orbital energy differences and eigenvalues for closed-
        ! and open-shell systems
        shell_scale = orbital_energy_scale(self%n_particle)

        ! level shift as an orbital energy, bounded by the lowest difference
        energy_shift = 0.0_rp
        if (present(level_shift)) energy_shift = level_shift / shell_scale
        energy_shift = min(energy_shift, self%lowest_energy_diff)

        ! weights of the constant and the exponentials for the scaled static part
        weights = [self%exponential_constant, self%exponential_weights * &
                   exp(self%exponents * (energy_shift - self%lowest_energy_diff))] / &
                  shell_scale

    end function level_shifted_weights

    function exponential_sum_x(self, vector, weights) result(sum_x)
        !
        ! this function applies the sum over the exponentials M_k with the given
        ! weights, the first of which is that of the constant, to a packed
        ! antisymmetric vector X, w_0 X + sum_k w_k M_k X M_k, where exponentials whose
        ! weight vanishes are left out; the result is antisymmetric as well, so that
        ! only its upper triangle is formed
        !
        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:), weights(:)
        real(rp), allocatable :: sum_x(:)

        integer(ip) :: i, k
        real(rp), allocatable :: x_full(:, :, :), sum_full(:, :, :)

        ! the constant only scales the vector
        sum_x = weights(1) * vector
        if (all(weights(2:) == 0.0_rp)) return

        ! add the upper triangle of M_k X M_k for every particle channel and
        ! exponential
        x_full = unpack_asymm(vector, self%n_particle, self%n_ao)
        allocate(sum_full, mold=x_full)
        sum_full = 0.0_rp
        do k = 1, size(self%exponents, kind=ip)
            if (weights(k + 1) == 0.0_rp) cycle
            do i = 1, self%n_particle
                call congruence_upper("N", self%exponentials(:, :, i, k), &
                                      x_full(:, :, i), weights(k + 1), 1.0_rp, &
                                      sum_full(:, :, i))
            end do
        end do
        deallocate(x_full)
        sum_x = sum_x + pack_asymm(sum_full, self%n_param)

    end function exponential_sum_x

    subroutine get_exponential_sum(largest, exponents, weights, constant)
        !
        ! this subroutine returns the exponents t_k and weights w_k, in order of
        ! decreasing exponents, and the constant c of the sum
        !
        !     1 / x ~ c + sum_k w_k exp(-t_k x)
        !
        ! for x between the smallest orbital energy difference resolved and the given
        ! largest one, with a relative error of up to about 12 %; below this range, it
        ! stays finite, as a preconditioner should; it is the trapezoidal rule for the
        ! integral of exp(-t x) over the logarithm of t, whose points have a fixed
        ! ratio r and whose weights are ln(r) t_k: the exponents start where the
        ! exponential of a larger one has decayed for the smallest difference, and end
        ! where that of a smaller one hardly varies up to the largest one, so that all
        ! of these are replaced by their values at a single point of the range, the
        ! constant; the positions of the first exponent and of this point minimize the
        ! largest relative error over all ranges, which a smaller position of the last
        ! exponent would only reduce slightly, at the cost of further exponentials
        !
        use otr_common, only: min_orbital_energy_diff

        real(rp), intent(in) :: largest
        real(rp), allocatable, intent(out) :: exponents(:), weights(:)
        real(rp), intent(out) :: constant

        real(rp), parameter :: ratio = 2.0_rp**n_exponent_squarings, &
                               first_position = 0.8_rp, last_position = 0.65_rp, &
                               constant_position = 0.7_rp
        real(rp) :: exponent, weight

        ! exponents down to the first one whose exponential hardly varies, but at least
        ! one
        exponent = first_position / min_orbital_energy_diff
        exponents = [exponent]
        do while (exponent / ratio * largest > last_position)
            exponent = exponent / ratio
            exponents = [exponents, exponent]
        end do
        weights = log(ratio) * exponents

        ! replace the exponentials of all smaller exponents by their values at a point
        ! of the range, until these no longer contribute
        constant = 0.0_rp
        do
            exponent = exponent / ratio
            weight = log(ratio) * exponent
            if (weight <= epsilon(1.0_rp) * constant) exit
            constant = constant + weight * exp(-exponent * constant_position * largest)
        end do

    end subroutine get_exponential_sum

    subroutine get_extremal_eigvals(matrix, dm, n_sub, occupied, eigvals, settings, &
                                    error)
        !
        ! this subroutine returns the lowest and the highest eigenvalue of a symmetric
        ! matrix which commutes with a density matrix within the occupied or the
        ! virtual space of that density matrix, whose dimension is given, from the
        ! Lanczos method, which only needs products of both matrices with vectors; the
        ! highest eigenvalue only enters the range of the exponential sum, so that the
        ! iterations end once the lowest one is converged
        !
        use opentrustregion_core, only: settings_type, symm_mat_diag

        real(rp), intent(in) :: matrix(:, :), dm(:, :)
        integer(ip), intent(in) :: n_sub
        logical, intent(in) :: occupied
        real(rp), intent(out) :: eigvals(2)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error

        ! largest number of iterations, number of iterations between convergence checks
        ! and largest error of the lowest eigenvalue, in Hartree, which is far below
        ! the smallest orbital energy difference the exponential sum resolves
        integer(ip), parameter :: max_lanczos_iter = 100, lanczos_check_interval = 10
        real(rp), parameter :: lanczos_thresh = 0.02_rp

        real(rp), parameter :: golden_ratio = 0.5_rp * (1.0_rp + sqrt(5.0_rp))
        integer(ip) :: n, n_iter, i
        real(rp) :: norm
        real(rp), allocatable :: vector(:), previous(:), product(:), &
                                 tridiagonal(:, :), ritz_vals(:), ritz_vecs(:, :)
        real(rp), external :: ddot, dnrm2
        external :: dgemv, daxpy

        ! initialize error flag
        error = 0

        ! start from a vector in the space without any regularity a symmetry of the
        ! molecule could make orthogonal to an eigenvector, which is the same for every
        ! call and leaves the random numbers of the solver alone
        n = size(matrix, 1, kind=ip)
        n_iter = min(n_sub, max_lanczos_iter)
        allocate(product(n), previous(n), tridiagonal(n_iter, n_iter))
        vector = [(modulo(real(i, kind=rp) * golden_ratio, 1.0_rp) - 0.5_rp, i=1, n)]
        call project(vector)
        vector = vector / dnrm2(n, vector, 1_ip)
        previous = 0.0_rp
        tridiagonal = 0.0_rp
        norm = 0.0_rp

        ! build the tridiagonal matrix of the Lanczos vectors, whose loss of
        ! orthogonality only repeats converged eigenvalues
        do i = 1, n_iter
            ! orthogonalize the product with the last vector against the last two and
            ! remove the rounding errors outside of the space
            call dgemv("N", n, n, 1.0_rp, matrix, n, vector, 1_ip, 0.0_rp, product, &
                       1_ip)
            tridiagonal(i, i) = ddot(n, vector, 1_ip, product, 1_ip)
            call daxpy(n, -tridiagonal(i, i), vector, 1_ip, product, 1_ip)
            call daxpy(n, -norm, previous, 1_ip, product, 1_ip)
            call project(product)
            norm = dnrm2(n, product, 1_ip)

            ! extremal eigenvalues of the tridiagonal matrix at every check, at the
            ! last iteration and if the vectors span an invariant space, until the
            ! residual norm of the lowest one, which bounds its error, is small
            if (modulo(i, lanczos_check_interval) == 0 .or. i == n_iter .or. &
                norm < lanczos_thresh) then
                allocate(ritz_vals(i), ritz_vecs(i, i))
                call symm_mat_diag(tridiagonal(:i, :i), ritz_vals, ritz_vecs, &
                                   settings, error)
                if (error /= 0) return
                eigvals = [ritz_vals(1), ritz_vals(i)]
                if (norm * abs(ritz_vecs(i, 1)) < lanczos_thresh) return
                deallocate(ritz_vals, ritz_vecs)
            end if
            if (i == n_iter) return

            ! next vector
            tridiagonal(i, i + 1) = norm
            tridiagonal(i + 1, i) = norm
            previous = vector
            vector = product / norm
        end do

    contains

        subroutine project(x)
            !
            ! this subroutine projects a vector onto the occupied or the virtual space
            !
            real(rp), intent(inout) :: x(:)

            real(rp), allocatable :: occupied_x(:)

            allocate(occupied_x(n))
            call dgemv("N", n, n, 1.0_rp, dm, n, x, 1_ip, 0.0_rp, occupied_x, 1_ip)
            if (occupied) then
                x = occupied_x
            else
                x = x - occupied_x
            end if

        end subroutine project

    end subroutine get_extremal_eigvals

    subroutine rotate_dm_ao(kappa, dm_oao, s_inv_sqrt, rot_dm_ao, settings, error, &
                            rot_dm_oao)
        !
        ! this subroutine returns the density matrix in the OAO basis rotated by the
        ! orbital rotation kappa, transformed to the AO basis by the inverse square
        ! root of the AO overlap matrix
        !
        use opentrustregion_core, only: settings_type
        use otr_common, only: matrix_exponential

        real(rp), intent(in) :: kappa(:), dm_oao(:, :, :), s_inv_sqrt(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error
        real(rp), intent(out), target :: rot_dm_ao(:, :, :)
        real(rp), intent(out), target, optional :: rot_dm_oao(:, :, :)

        real(rp), allocatable :: kappa_full(:, :, :), u(:, :), temp(:, :)
        real(rp), pointer :: rot_dm_oao_ptr(:, :, :)
        integer(ip) :: n_ao, n_particle, i
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs and particles
        n_ao = size(dm_oao, 1, kind=ip)
        n_particle = size(dm_oao, 3, kind=ip)

        ! the rotated density matrix in the OAO basis is formed in the requested array
        ! or, without one, in that of the AO basis, in which it is transformed in place
        if (present(rot_dm_oao)) then
            rot_dm_oao_ptr => rot_dm_oao
        else
            rot_dm_oao_ptr => rot_dm_ao
        end if

        ! rotate the density matrix of every particle channel by the exponential of its
        ! rotation, which is formed and used in turn, with a work array only allocated
        ! once the exponential is formed, so that besides the rotations only the
        ! workspace of the exponential exists while it is formed, and the rotations are
        ! freed before the purification and the transformation to the AO basis
        kappa_full = unpack_asymm(kappa, n_particle, n_ao)
        do i = 1, n_particle
            u = matrix_exponential(kappa_full(:, :, i), settings, error)
            if (error /= 0) return
            allocate(temp(n_ao, n_ao))
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, u, &
                       n_ao, 0.0_rp, temp, n_ao)
            call dgemm("T", "N", n_ao, n_ao, n_ao, 1.0_rp, u, n_ao, temp, n_ao, &
                       0.0_rp, rot_dm_oao_ptr(:, :, i), n_ao)
            deallocate(u, temp)
        end do
        deallocate(kappa_full)

        ! purify density matrix
        call purify(rot_dm_oao_ptr)

        ! transform density matrix from OAO basis to AO basis in place
        if (present(rot_dm_oao)) rot_dm_ao = rot_dm_oao
        call symmetric_transformation(s_inv_sqrt, rot_dm_ao)

    end subroutine rotate_dm_ao

    function hess_x_static_oao(x_full, fock_static) result(hess_x_full)
        !
        ! this function applies the static part of the Hessian in the OAO basis (which
        ! is built from the virtual-virtual minus the occupied-occupied part of the
        ! Fock matrix) to the unpacked trial vector of every particle channel, leaving
        ! the projection onto the occupied-virtual and virtual-occupied subspace, the
        ! scaling and the packing to the caller, so that the exact Hessian linear
        ! transformation can project the static and response parts together
        !
        real(rp), intent(in) :: x_full(:, :, :), fock_static(:, :, :)
        real(rp), allocatable :: hess_x_full(:, :, :)

        integer(ip) :: n_ao, i
        external :: dgemm

        ! number of AOs
        n_ao = size(x_full, 1, kind=ip)

        ! apply the static part (F_vv - F_oo) X - h.c. to every particle channel
        allocate(hess_x_full, mold=x_full)
        do i = 1, size(x_full, 3, kind=ip)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, fock_static(:, :, i), n_ao, &
                       x_full(:, :, i), n_ao, 0.0_rp, hess_x_full(:, :, i), n_ao)
            call add_transpose(hess_x_full(:, :, i), 1.0_rp, -1.0_rp)
        end do

    end function hess_x_static_oao

    function project_ov(matrix, dm_oao) result(projected_matrix)
        !
        ! this function projects a matrix onto the occupied-virtual block of the
        ! provided density matrix D as D M (I - D), whose difference with its
        ! transpose, which pack_add_transpose packs, is the projection onto the
        ! occupied-virtual and virtual-occupied subspace in antisymmetric form,
        ! discarding the redundant occupied-occupied and virtual-virtual contributions;
        ! for a symmetric matrix (e.g. a Fock response) this antisymmetrizes the
        ! retained occupied-virtual block, while for an already antisymmetric matrix
        ! (e.g. an orbital rotation) it reproduces its occupied-virtual and
        ! virtual-occupied contributions unchanged
        !
        real(rp), intent(in) :: matrix(:, :, :), dm_oao(:, :, :)
        real(rp), allocatable :: projected_matrix(:, :, :)

        integer(ip) :: n_ao, i, j
        real(rp), allocatable :: proj_v(:, :), temp(:, :)
        external :: dgemm

        ! number of AOs
        n_ao = size(matrix, 1)

        allocate(projected_matrix(n_ao, n_ao, size(matrix, 3)), proj_v(n_ao, n_ao), &
                 temp(n_ao, n_ao))
        do i = 1, size(matrix, 3)
            ! construct projection matrix on virtual space (I-D)
            proj_v = 0.0_rp
            do j = 1, n_ao
                proj_v(j, j) = 1.0_rp
            end do
            proj_v = proj_v - dm_oao(:, :, i)

            ! construct occupied-virtual contributions DM(I-D)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, matrix(:, :, i), n_ao, &
                       proj_v, n_ao, 0.0_rp, temp, n_ao)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, &
                       temp, n_ao, 0.0_rp, projected_matrix(:, :, i), n_ao)
        end do
        deallocate(proj_v, temp)

    end function project_ov

    function project_symm(x_full, dm_oao) result(projected_matrix)
        !
        ! this function projects an antisymmetric orbital-rotation matrix onto the
        ! occupied-virtual and virtual-occupied subspace of the provided density matrix
        ! and returns the result in symmetric form, i.e. the density matrix response to
        ! the rotation, discarding the redundant occupied-occupied and virtual-virtual
        ! contributions
        !
        real(rp), intent(in) :: x_full(:, :, :), dm_oao(:, :, :)
        real(rp), allocatable :: projected_matrix(:, :, :)

        integer(ip) :: n_ao, i
        real(rp), allocatable :: temp(:, :)
        external :: dgemm

        ! number of AOs
        n_ao = size(x_full, 1)

        allocate(projected_matrix(n_ao, n_ao, size(x_full, 3)), temp(n_ao, n_ao))
        do i = 1, size(x_full, 3)
            ! construct product of density matrix and trial vector D*X
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, &
                       x_full(:, :, i), n_ao, 0.0_rp, temp, n_ao)

            ! symmetrize to get density matrix response
            projected_matrix(:, :, i) = temp
            call add_transpose(projected_matrix(:, :, i), 1.0_rp, 1.0_rp)
        end do
        deallocate(temp)

    end function project_symm

    subroutine purify(dm)
        !
        ! this subroutine purifies the density matrix of every particle channel
        ! (dm_purified = 3*dm^2 - 2*dm^3)
        !
        real(rp), intent(inout) :: dm(:, :, :)

        real(rp), allocatable :: dm_squared(:, :), dm_cubed(:, :)
        integer(ip) :: n, i
        external :: dgemm

        ! size
        n = size(dm, 1)

        ! allocate arrays
        allocate(dm_squared(n, n), dm_cubed(n, n))

        do i = 1, size(dm, 3)
            ! square density matrix
            call dgemm("N", "N", n, n, n, 1.0_rp, dm(:, :, i), n, dm(:, :, i), n, &
                       0.0_rp, dm_squared, n)

            ! cube density matrix
            call dgemm("N", "N", n, n, n, 1.0_rp, dm_squared, n, dm(:, :, i), n, &
                       0.0_rp, dm_cubed, n)

            ! purify density matrix
            dm(:, :, i) = 3.0_rp * dm_squared - 2.0_rp * dm_cubed
        end do
        deallocate(dm_squared, dm_cubed)

    end subroutine purify

    subroutine symmetric_transformation(trans_matrix, matrix)
        !
        ! this subroutine performs a symmetric transformation (X' = U * X * U) of the
        ! matrix of every particle channel in place
        !
        real(rp), intent(in) :: trans_matrix(:, :)
        real(rp), intent(inout) :: matrix(:, :, :)

        real(rp), allocatable :: temp(:, :)
        integer(ip) :: n, i
        external :: dgemm

        n = size(matrix, 1)

        allocate(temp(n, n))
        do i = 1, size(matrix, 3)
            call dgemm("N", "N", n, n, n, 1.0_rp, trans_matrix, n, matrix(:, :, i), n, &
                       0.0_rp, temp, n)
            call dgemm("N", "N", n, n, n, 1.0_rp, temp, n, trans_matrix, n, 0.0_rp, &
                       matrix(:, :, i), n)
        end do
        deallocate(temp)

    end subroutine symmetric_transformation

    function unpack_asymm(matrix_nonred, n_particle, n_ao) result(matrix)
        !
        ! this function unpacks an antisymmetric matrix and returns the resulting
        ! unpacked matrix, every element of the strictly upper triangle and its negated
        ! mirror element in one pass, in square tiles, so that the elements of the
        ! lower triangle, which lie across columns, stay in cache
        !
        real(rp), intent(in) :: matrix_nonred(:)
        integer(ip), intent(in) :: n_particle, n_ao
        real(rp), allocatable :: matrix(:, :, :)

        integer(ip) :: i, j, k, i_tile, j_tile, offset

        ! unpack the parameters of every particle channel, of which column j holds the
        ! j - 1 above the diagonal, after the (j - 1) (j - 2) / 2 of the columns before
        allocate(matrix(n_ao, n_ao, n_particle))
        do k = 1, n_particle
            offset = (k - 1) * n_ao * (n_ao - 1) / 2
            do j_tile = 1, n_ao, transpose_tile
                do i_tile = 1, j_tile, transpose_tile
                    do j = j_tile, min(j_tile + transpose_tile - 1, n_ao)
                        do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                            matrix(i, j, k) = &
                                matrix_nonred(offset + (j - 1) * (j - 2) / 2 + i)
                            matrix(j, i, k) = -matrix(i, j, k)
                        end do
                    end do
                end do
            end do
            do j = 1, n_ao
                matrix(j, j, k) = 0.0_rp
            end do
        end do

    end function unpack_asymm

    function pack_asymm(matrix, n_param) result(matrix_nonred)
        !
        ! this function packs the upper triangles of the antisymmetric matrices of every
        ! particle channel into a parameter vector
        !
        real(rp), intent(in) :: matrix(:, :, :)
        integer(ip), intent(in) :: n_param
        real(rp), allocatable :: matrix_nonred(:)

        integer(ip) :: idx, j, k

        ! allocate non-redundant parameter vector
        allocate(matrix_nonred(n_param))

        ! pack the strictly upper triangle of every particle channel, one contiguous
        ! column at a time
        idx = 0
        do k = 1, size(matrix, 3, kind=ip)
            do j = 1, size(matrix, 2, kind=ip)
                matrix_nonred(idx + 1:idx + j - 1) = matrix(:j - 1, j, k)
                idx = idx + j - 1
            end do
        end do

    end function pack_asymm

    subroutine add_transpose(matrix, alpha, beta)
        !
        ! this subroutine replaces a square matrix M in place by alpha M + beta M^T,
        ! pair by pair of the elements mirrored across the diagonal, in square tiles,
        ! so that the elements of the lower triangle, which lie across columns, stay in
        ! cache, unlike in an element-wise transposition
        !
        real(rp), intent(inout) :: matrix(:, :)
        real(rp), intent(in) :: alpha, beta

        integer(ip) :: n, i, j, i_tile, j_tile
        real(rp) :: upper, lower

        ! size of the matrix
        n = size(matrix, 1, kind=ip)

        ! combine every pair of off-diagonal elements, tile by tile
        do j_tile = 1, n, transpose_tile
            do i_tile = 1, j_tile, transpose_tile
                do j = j_tile, min(j_tile + transpose_tile - 1, n)
                    do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                        upper = matrix(i, j)
                        lower = matrix(j, i)
                        matrix(i, j) = alpha * upper + beta * lower
                        matrix(j, i) = alpha * lower + beta * upper
                    end do
                end do
            end do
        end do

        ! scale the diagonal, which is its own transpose
        do j = 1, n
            matrix(j, j) = (alpha + beta) * matrix(j, j)
        end do

    end subroutine add_transpose

    function pack_add_transpose(matrix, alpha, beta, n_param) result(matrix_nonred)
        !
        ! this function packs the strictly upper triangles of alpha M + beta M^T of the
        ! matrices M of every particle channel into a parameter vector, which is that
        ! of an antisymmetric matrix for alpha = -beta, without forming them, in square
        ! tiles, so that the elements of the lower triangle, which lie across columns,
        ! stay in cache
        !
        real(rp), intent(in) :: matrix(:, :, :)
        real(rp), intent(in) :: alpha, beta
        integer(ip), intent(in) :: n_param
        real(rp), allocatable :: matrix_nonred(:)

        integer(ip) :: n, i, j, k, i_tile, j_tile, offset

        ! size of the matrices
        n = size(matrix, 1, kind=ip)

        ! pack the combined elements of every particle channel, of which column j holds
        ! the j - 1 above the diagonal, after the (j - 1) (j - 2) / 2 of the columns
        ! before
        allocate(matrix_nonred(n_param))
        do k = 1, size(matrix, 3, kind=ip)
            offset = (k - 1) * n * (n - 1) / 2
            do j_tile = 1, n, transpose_tile
                do i_tile = 1, j_tile, transpose_tile
                    do j = j_tile, min(j_tile + transpose_tile - 1, n)
                        do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                            matrix_nonred(offset + (j - 1) * (j - 2) / 2 + i) = &
                                alpha * matrix(i, j, k) + beta * matrix(j, i, k)
                        end do
                    end do
                end do
            end do
        end do

    end function pack_add_transpose

    subroutine congruence_upper(trans, transformation, matrix, alpha, beta, congruence)
        !
        ! this subroutine forms the upper triangle of alpha op(T) X op(T)^T + beta C in
        ! C for a transformation T, with op(T) = T for trans = "N" and op(T) = T^T for
        ! trans = "T", and an antisymmetric or symmetric matrix X, so that the result
        ! is antisymmetric or symmetric as well and its upper triangle determines it;
        ! the lower triangle of C is left partly overwritten
        !
        character(len=1), intent(in) :: trans
        real(rp), intent(in), contiguous :: transformation(:, :), matrix(:, :)
        real(rp), intent(in) :: alpha, beta
        real(rp), intent(inout), contiguous :: congruence(:, :)

        ! number of blocks of columns in which the second product is formed down to the
        ! last row of the upper triangle in the block, which saves almost half of its
        ! operations
        integer(ip), parameter :: n_triangle_blocks = 8

        integer(ip) :: n, width, first, last
        real(rp), allocatable :: temp(:, :)
        external :: dgemm

        ! size of the matrices
        n = size(matrix, 1, kind=ip)

        ! product of X and op(T)^T
        allocate(temp(n, n))
        call dgemm("N", merge("T", "N", trans == "N"), n, n, n, 1.0_rp, matrix, n, &
                   transformation, n, 0.0_rp, temp, n)

        ! product of op(T) and the above in blocks of columns down to the last row of
        ! the upper triangle in the block, of which op(T) only enters the first rows
        width = (n - 1) / n_triangle_blocks + 1
        do first = 1, n, width
            last = min(first + width - 1, n)
            call dgemm(trans, "N", last, last - first + 1, n, alpha, transformation, &
                       n, temp(:, first:last), n, beta, congruence(:, first:last), n)
        end do
        deallocate(temp)

    end subroutine congruence_upper

end module otr_oao
