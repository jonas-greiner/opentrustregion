! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_density_qn

    use opentrustregion_core, only: rp, ip, kw_len
    use otr_common, only: orbital_settings_type, orbital_basis_type, extension_type
    use otr_oao, only: oao_type
    use otr_mo, only: mo_type
    use, intrinsic :: iso_fortran_env, only: int64

    implicit none

    ! define useful parameters
    real(rp), parameter :: history_window_factor = 2.0_rp, &
                           ms_sr1_skip_thresh = 0.05_rp, &
                           eig_val_noise_factor = 10.0_rp, history_span_thresh = 1e-6_rp

    ! settings of density QN; the part of the approximate Hessian the preconditioners
    ! are built from (precond_hess) defaults to the sentinel "none", which the factory
    ! resolves to the default of the orbital basis
    type, extends(orbital_settings_type) :: density_qn_settings_type
        logical :: history_on_disk = .false.
        character(len=kw_len) :: qn_method = "ms_sr1", precond_hess = "none"
    end type

    ! the parent component is given explicitly, since Flang 21 crashes on the default
    ! structure constructor of a type that adds components to a parent from another
    ! module
    type(density_qn_settings_type), parameter :: default_density_qn_settings = &
        density_qn_settings_type(orbital_settings_type=orbital_settings_type())

    ! warning for settings that were not initialized
    character(len=*), parameter :: density_qn_settings_uninitialized_warning_msg = &
        "Density QN settings were not initialized. All density QN settings are set "// &
        "to default values"

    ! error origin of the density QN extension, with which its factory and object tag
    ! the errors they detect themselves, and of its density matrix evaluating function,
    ! with which its invoke routines tag the errors the function returns
    integer(ip), parameter :: error_density_qn = 5300, &
                              error_density_qn_evaluate_dm = 7300

    ! define setting options
    character(len=kw_len), parameter :: qn_methods(5) = &
        [character(len=kw_len) :: "arh", "sym_arh", "ms_psb", "ms_sp", "ms_sr1"]
    character(len=kw_len), parameter :: precond_hess_options(3) = &
        [character(len=kw_len) :: "none", "full", "static"]

    ! micro iteration limit of the subsystem solver, which the linear transformations
    ! of the approximate Hessian make cheap compared to the function evaluations
    integer(ip), parameter :: density_qn_n_micro = 300

    abstract interface
        subroutine density_qn_evaluate_dm_cs_type( &
            dm, energy, fock, v_coulomb, v_exchange, v_nonlinear, error, context)
            import :: rp, ip

            real(rp), intent(in), target, contiguous :: dm(:, :)
            real(rp), intent(out) :: energy
            real(rp), intent(out), optional, target, contiguous :: &
                fock(:, :), v_coulomb(:, :), v_exchange(:, :), v_nonlinear(:, :)
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine density_qn_evaluate_dm_cs_type

        subroutine density_qn_evaluate_dm_os_type( &
            dm, energy, fock, v_coulomb, v_exchange, v_nonlinear, error, context)
            import :: rp, ip

            real(rp), intent(in), target :: dm(:, :, :)
            real(rp), intent(out) :: energy
            real(rp), intent(out), optional, target :: &
                fock(:, :, :), v_coulomb(:, :, :), v_exchange(:, :, :), &
                v_nonlinear(:, :, :)
            integer(ip), intent(out) :: error
            class(*), intent(in), pointer :: context
        end subroutine density_qn_evaluate_dm_os_type
    end interface

    ! point of the history in the history basis: the density matrix and the Coulomb,
    ! exact-exchange and non-linear potentials evaluated at it, as the triangles of the
    ! symmetric matrices of every particle channel, of which an exact-exchange or
    ! non-linear potential that vanishes, as without exact exchange or for
    ! Hartree-Fock, is marked as vanishing rather than stored, and, for a trial point
    ! the objective function added since the orbitals last moved, the step leading to
    ! it, kept as separate allocatable arrays, so that the history moves its entries
    ! rather than copying them; with the history on disk, the triangles are not held
    ! but written to the file of the history one after the other in this order from the
    ! position of the entry
    type :: history_entry_type
        real(rp), allocatable :: dm(:, :), v_coulomb(:, :), v_exchange(:, :), &
                                 v_nonlinear(:, :), step(:)
        logical :: exchange_vanishes = .false., nonlinear_vanishes = .false.
        integer(int64) :: position = 0
    end type

    ! file of the history on disk, a scratch file, which the runtime creates in the
    ! directory TMPDIR names and deletes when it is closed or the process ends, opened
    ! with the first entry written to it, so that the temporaries of the construction
    ! of the object holding it never hold an open file, and closed when it is finalized
    ! with that object, so that a copy of the object would close the file of the
    ! original; the end is the position after the last entry, and positions in the
    ! file, which count bytes of the whole history and are no BLAS arguments, are
    ! 64-bit integers whatever the integer size of the library, since the file outgrows
    ! 32-bit ones long before any count of elements does
    type :: history_file_type
        logical :: opened = .false.
        integer :: unit = -1
        integer(int64) :: end = 1
    contains
        final :: close_history_file
    end type

    ! blocks of the directions of the low-rank part of the approximate Hessian, the
    ! density matrix and the potential difference directions of the linear and the
    ! non-linear system, which the model builders store in the columns the QN method
    ! gives them among the expansion or projection directions
    integer(ip), parameter :: dm_dirs_block = 1, linear_potential_dirs_block = 2, &
                              dm_nonlinear_dirs_block = 3, &
                              nonlinear_potential_dirs_block = 4

    ! quantities of the history entries, whose differences from the current point the
    ! directions of the low-rank part combine, and their number
    integer(ip), parameter :: dm_quantity = 1, coulomb_quantity = 2, &
                              exchange_quantity = 3, nonlinear_quantity = 4, &
                              n_quantities = 4

    ! label of the linear potential, the Coulomb minus the exact-exchange potential,
    ! which is not a quantity of its own but a combination of two of them
    integer(ip), parameter :: linear_quantity = n_quantities + 1

    ! density QN object, holding the approximate Hessian model built from the history
    ! of the orbitals it points to; the operations on the orbital basis which only
    ! density QN needs are type-bound procedures of the types extending it for the MO
    ! and the OAO basis, which also point to the orbital object as an MO or OAO object
    ! for the quantities of the basis; the history is kept in a fixed orthonormal basis
    ! of the orbital space, the history basis, of dimension n_hist, and holds the
    ! current point, like the history entries, as the triangles of its matrices; the
    ! low-rank part of the model holds the numbers of directions of its linear and
    ! non-linear system, the potential difference directions of multisecant SR1
    ! counting those of the Coulomb and the exact-exchange term, and its directions in
    ! the eigenbasis of the static part of the orbital basis or, without the response
    ! in the preconditioner, their coefficients over the differences of the quantities
    ! of the history entries from the current point together with the partition of the
    ! current point, if the orbital basis does not hold it, with which the Hessian
    ! linear transformation forms them from the history
    type, abstract, extends(extension_type) :: density_qn_type
        type(density_qn_settings_type) :: settings
        logical :: evaluation_stale = .true., model_stale = .false., &
                   current_in_history = .false., term_overlaps_stale = .true.
        integer(ip) :: n_hist, n_linear_dirs = 0, n_nonlinear_dirs = 0
        class(orbital_basis_type), pointer :: orbitals => null()
        real(rp), allocatable :: &
            dm_current(:, :), v_coulomb(:, :), v_exchange(:, :), v_nonlinear(:, :), &
            a_sym(:, :), a_sym_nonlinear(:, :), a_inv(:, :), a_inv_comb(:, :), &
            expansion_dirs(:, :), projection_dirs(:, :), coupling_matrix(:, :), &
            partition(:, :, :), term_overlaps(:, :, :)
        type(history_entry_type), allocatable :: history(:)
        type(history_file_type) :: history_file
        real(rp) :: step_norm_ratio = 1.0_rp
        procedure(density_qn_evaluate_dm_cs_type), pointer, nopass :: &
            evaluate_dm_cs => null()
        procedure(density_qn_evaluate_dm_os_type), pointer, nopass :: &
            evaluate_dm_os => null()
    contains
        procedure :: update_orbs => update_orbs_density_qn
        procedure :: obj_func => obj_func_density_qn
        procedure :: hess_x => hess_x_density_qn
        procedure :: precond => precond_density_qn
        procedure :: precond_pd => precond_pd_density_qn
        procedure :: get_extra_trial_vectors => get_extra_trial_vectors_density_qn
        procedure :: inv_hess_x => inv_hess_x_density_qn
        procedure :: inv_pd_hess_x => inv_pd_hess_x_density_qn
        procedure :: dirs_overlap => dirs_overlap_density_qn
        procedure :: build_hess_model_cs
        procedure :: build_hess_model_os
        procedure :: rebuild_stale_hess_model
        procedure :: discard_low_rank_hess_factors
        procedure :: low_rank_columns
        procedure :: store_low_rank_dirs
        procedure :: get_low_rank_hess_factors
        procedure :: history_window
        procedure :: find_trial
        procedure :: difference_columns
        procedure :: read_difference
        procedure :: read_entry
        procedure :: history_channel_rows
        procedure :: prepend
        procedure(rotate_trial_density_qn_type), deferred :: rotate_trial
        procedure(history_dm_density_qn_type), deferred :: history_dm
        procedure(to_basis_density_qn_type), deferred :: to_orbital_basis
        procedure(to_basis_density_qn_type), deferred :: to_history_basis
        procedure(ov_partition_density_qn_type), deferred :: ov_partition
        procedure(pack_differences_density_qn_type), deferred :: pack_differences
        procedure(pack_adjoint_density_qn_type), deferred :: pack_adjoint
        procedure(channel_rows_density_qn_type), deferred :: packed_channel_rows
        procedure(hess_x_static_density_qn_type), deferred :: hess_x_static
    end type

    abstract interface
        subroutine rotate_trial_density_qn_type(self, kappa, rot_dm_ao, rot_dm_hist, &
                                                error)
            import :: density_qn_type, rp, ip

            class(density_qn_type), intent(in) :: self
            real(rp), intent(in) :: kappa(:)
            real(rp), intent(out) :: rot_dm_ao(:, :, :), rot_dm_hist(:, :, :)
            integer(ip), intent(out) :: error
        end subroutine rotate_trial_density_qn_type

        function history_dm_density_qn_type(self) result(dm)
            import :: density_qn_type, rp

            class(density_qn_type), intent(in) :: self
            real(rp), allocatable :: dm(:, :, :)
        end function history_dm_density_qn_type

        subroutine to_basis_density_qn_type(self, matrix)
            import :: density_qn_type, rp

            class(density_qn_type), intent(in) :: self
            real(rp), allocatable, intent(inout) :: matrix(:, :, :)
        end subroutine to_basis_density_qn_type

        subroutine ov_partition_density_qn_type(self, partition, error)
            import :: density_qn_type, rp, ip

            class(density_qn_type), intent(in) :: self
            real(rp), intent(out), allocatable :: partition(:, :, :)
            integer(ip), intent(out) :: error
        end subroutine ov_partition_density_qn_type

        subroutine pack_differences_density_qn_type(self, cols, partition, packed, &
                                                    sources)
            import :: density_qn_type, rp, ip

            class(density_qn_type), intent(in) :: self
            real(rp), intent(in) :: cols(:, :)
            real(rp), intent(in), allocatable :: partition(:, :, :)
            real(rp), intent(out), allocatable :: packed(:, :)
            integer(ip), intent(in), optional :: sources(:)
        end subroutine pack_differences_density_qn_type

        function pack_adjoint_density_qn_type(self, x) result(adjoint)
            import :: density_qn_type, rp

            class(density_qn_type), intent(in) :: self
            real(rp), intent(in) :: x(:)
            real(rp), allocatable :: adjoint(:, :)
        end function pack_adjoint_density_qn_type

        function channel_rows_density_qn_type(self) result(rows)
            import :: density_qn_type, ip

            class(density_qn_type), intent(in) :: self
            integer(ip), allocatable :: rows(:, :)
        end function channel_rows_density_qn_type

        function hess_x_static_density_qn_type(self, x) result(hess_x)
            import :: density_qn_type, rp

            class(density_qn_type), intent(in) :: self
            real(rp), intent(in) :: x(:)
            real(rp), allocatable :: hess_x(:)
        end function hess_x_static_density_qn_type
    end interface

    ! density QN object for the MO basis, whose quantities the MO object holds; its
    ! history basis is spanned by the MOs it was constructed with (history_coeff, with
    ! history_ovlp_coeff the AO overlap matrix times these), which are only rotated
    ! among each other by the orbital updates, so that history matrices taken in it
    ! once keep their inner products in the MO basis of every later point
    type, extends(density_qn_type) :: density_qn_mo_type
        type(mo_type), pointer :: mo => null()
        real(rp), allocatable :: history_coeff(:, :), history_ovlp_coeff(:, :)
    contains
        procedure :: rotate_trial => rotate_trial_density_qn_mo
        procedure :: history_dm => history_dm_density_qn_mo
        procedure :: to_orbital_basis => to_orbital_basis_density_qn_mo
        procedure :: to_history_basis => to_history_basis_density_qn_mo
        procedure :: ov_partition => ov_partition_density_qn_mo
        procedure :: pack_differences => pack_differences_density_qn_mo
        procedure :: pack_adjoint => pack_adjoint_density_qn_mo
        procedure :: dm_from_orbitals => dm_from_orbitals_density_qn_mo
        procedure :: packed_channel_rows => packed_channel_rows_density_qn_mo
        procedure :: hess_x_static => hess_x_static_density_qn_mo
    end type

    ! density QN object for the OAO basis, whose quantities the OAO object holds; its
    ! history basis is the OAO basis itself
    type, extends(density_qn_type) :: density_qn_oao_type
        type(oao_type), pointer :: oao => null()
    contains
        procedure :: rotate_trial => rotate_trial_density_qn_oao
        procedure :: history_dm => history_dm_density_qn_oao
        procedure :: to_orbital_basis => to_orbital_basis_density_qn_oao
        procedure :: to_history_basis => to_orbital_basis_density_qn_oao
        procedure :: ov_partition => ov_partition_density_qn_oao
        procedure :: pack_differences => pack_differences_density_qn_oao
        procedure :: pack_adjoint => pack_adjoint_density_qn_oao
        procedure :: packed_channel_rows => packed_channel_rows_density_qn_oao
        procedure :: hess_x_static => hess_x_static_density_qn_oao
        procedure :: dirs_overlap => dirs_overlap_density_qn_oao
    end type

    ! define the constructors for these types
    interface density_qn_mo_type
        module procedure construct_density_qn_mo
    end interface

    interface density_qn_oao_type
        module procedure construct_density_qn_oao
    end interface

contains

    subroutine density_qn_factory_cs(evaluate_dm_cs, update_orbs_density_qn_funptr, &
                                     obj_func_density_qn_funptr, solver_settings, &
                                     solver_state, error, settings)
        !
        ! this function returns the density QN orbital updating function and objective
        ! function for the closed-shell case and wires the solver settings with a new
        ! density QN object, which they own, building on the orbital basis object the
        ! settings were last wired with by an MO or OAO factory, whose orbitals it
        ! moves; see density_qn_factory_common
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: extension_level, extension_solver_settings_type

        procedure(density_qn_evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(update_orbs_type), intent(out), pointer :: &
            update_orbs_density_qn_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_density_qn_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(density_qn_settings_type), intent(in), optional :: settings

        procedure(density_qn_evaluate_dm_os_type), pointer :: evaluate_dm_os

        ! call common setup with the closed-shell density matrix evaluating function on
        ! the level of the orbital basis object, which is the context of the settings
        evaluate_dm_os => null()
        call density_qn_factory_common( &
            extension_level(solver_settings%context), evaluate_dm_cs, evaluate_dm_os, &
            update_orbs_density_qn_funptr, obj_func_density_qn_funptr, &
            solver_settings, solver_state, error, settings)

    end subroutine density_qn_factory_cs

    subroutine density_qn_factory_os(evaluate_dm_os, update_orbs_density_qn_funptr, &
                                     obj_func_density_qn_funptr, solver_settings, &
                                     solver_state, error, settings)
        !
        ! this function returns the density QN orbital updating function and objective
        ! function for the open-shell case and wires the solver settings with a new
        ! density QN object, which they own, building on the orbital basis object the
        ! settings were last wired with by an MO or OAO factory, whose orbitals it
        ! moves; see density_qn_factory_common
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: extension_level, extension_solver_settings_type

        procedure(density_qn_evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: &
            update_orbs_density_qn_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_density_qn_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(density_qn_settings_type), intent(in), optional :: settings

        procedure(density_qn_evaluate_dm_cs_type), pointer :: evaluate_dm_cs

        ! call common setup with the open-shell density matrix evaluating function on
        ! the level of the orbital basis object, which is the context of the settings
        evaluate_dm_cs => null()
        call density_qn_factory_common( &
            extension_level(solver_settings%context), evaluate_dm_cs, evaluate_dm_os, &
            update_orbs_density_qn_funptr, obj_func_density_qn_funptr, &
            solver_settings, solver_state, error, settings)

    end subroutine density_qn_factory_os

    subroutine density_qn_factory_common( &
        level, evaluate_dm_cs, evaluate_dm_os, update_orbs_density_qn_funptr, &
        obj_func_density_qn_funptr, solver_settings, solver_state, error, settings)
        !
        ! this subroutine sets up a new density QN object on the orbital basis object
        ! of the given level, with the density matrix evaluating function of the shell
        ! of its orbitals, wires the solver settings with it and returns its orbital
        ! updating function and objective function; the object moves the orbitals of
        ! the orbital basis object, whose positive-definite preconditioner and extra
        ! trial vectors it uses, leaves the projection to the settings the orbital
        ! basis object wired, which apply that of the OAO object followed by the host's
        ! in the OAO basis and only the host's in the MO basis, whose parameters are
        ! non-redundant, and reads the state of the solver from the record the host
        ! also passes to the solver; the settings are also asked to rebuild the Hessian
        ! information of the subsystem solver after rejected steps and told whether the
        ! approximate Hessian is symmetric
        !
        use opentrustregion_core, only: verbosity_error, obj_func_type, &
                                        update_orbs_type, solver_settings_type, &
                                        solver_state_type, add_error_origin
        use otr_common, only: extension_level_type, update_orbs_callback, &
                              obj_func_callback, extension_solver_settings_type

        type(extension_level_type), intent(in), pointer :: level
        procedure(density_qn_evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(density_qn_evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: &
            update_orbs_density_qn_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_density_qn_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(density_qn_settings_type), intent(in), optional :: settings

        type(density_qn_settings_type) :: local_settings
        class(extension_type), allocatable, target :: object

        ! initialize error flag and the returned functions
        error = 0
        update_orbs_density_qn_funptr => null()
        obj_func_density_qn_funptr => null()

        ! work on a copy of the given settings or, without any, of the default settings
        if (present(settings)) then
            local_settings = settings
        else
            local_settings = default_density_qn_settings
        end if

        ! perform sanity check, which also converts the QN method to lowercase
        call density_qn_sanity_check(local_settings, error)
        call add_error_origin(error, error_density_qn, local_settings)
        if (error /= 0) return

        ! set up the object in the basis of the orbital basis object of the level,
        ! pointing to its orbitals, and resolve the default of the preconditioners,
        ! which include the response part in the MO basis, whose directions are cheap,
        ! and not in the OAO basis, where the overlaps of its directions take dense
        ! products with the inverse of the static part that cost more time than the
        ! micro-iterations they save
        if (associated(level)) then
            select type (orbitals => level%extension)
            type is (mo_type)
                allocate(object, source=density_qn_mo_type(orbitals))
                if (local_settings%precond_hess == "none") &
                    local_settings%precond_hess = "full"
            type is (oao_type)
                allocate(object, source=density_qn_oao_type(orbitals))
                if (local_settings%precond_hess == "none") &
                    local_settings%precond_hess = "static"
            end select
        end if
        if (.not. allocated(object)) then
            call local_settings%log("The solver settings have to be those an MO or "// &
                                    "OAO factory wired last.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_density_qn, local_settings)
            return
        end if

        ! the object evaluates the density matrices of the shell of the orbitals with
        ! its own settings, so the density matrix evaluating function of that shell has
        ! to be given
        select type (object)
        class is (density_qn_type)
            if (.not. merge(associated(evaluate_dm_cs), associated(evaluate_dm_os), &
                            object%orbitals%n_particle == 1)) then
                call local_settings%log("The density matrix evaluating function of "// &
                                        "the shell of the orbitals has to be given.", &
                                        verbosity_error, .true.)
                error = 1
                call add_error_origin(error, error_density_qn, local_settings)
                return
            end if
            object%error_origin = error_density_qn
            object%settings = local_settings
            object%evaluate_dm_cs => evaluate_dm_cs
            object%evaluate_dm_os => evaluate_dm_os
        end select

        ! wire the solver settings with the object, which reads the record of the state
        ! and saves the host's callback functions and host contexts, let the settings
        ! own it and adjust them to the approximate Hessian
        call solver_settings%wire(object, solver_state, local_settings, error)
        call add_error_origin(error, error_density_qn, local_settings)
        if (error /= 0) return
        call density_qn_set_solver_settings(solver_settings%solver_settings_type, &
                                            local_settings)

        ! get the orbital updating function and the objective function of the object
        update_orbs_density_qn_funptr => update_orbs_callback
        obj_func_density_qn_funptr => obj_func_callback

    end subroutine density_qn_factory_common

    subroutine density_qn_sanity_check(settings, error)
        !
        ! this subroutine performs a sanity check for density QN input parameters
        !
        use opentrustregion_core, only: verbosity_error, string_to_lowercase

        type(density_qn_settings_type), intent(inout) :: settings
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        ! convert strings to lowercase
        settings%qn_method = string_to_lowercase(settings%qn_method)
        settings%precond_hess = string_to_lowercase(settings%precond_hess)

        ! check for character options
        if (.not. any(settings%qn_method == qn_methods)) then
            call settings%log("QN method option unknown. Possible values are "// &
                              """arh"" (standard ARH), ""sym_arh"" (symmetrized "// &
                              "ARH), ""ms_sp"" (subspace-projected multisecant "// &
                              "method), ""ms_psb"" (multisecant PSB), and "// &
                              """ms_sr1"" (multisecant SR1 version).", &
                              verbosity_error, .true.)
            error = 1
            return
        end if
        if (.not. any(settings%precond_hess == precond_hess_options)) then
            call settings%log("Preconditioner Hessian option unknown. Possible "// &
                              "values are ""full"" (static and response part) and "// &
                              """static"" (static part alone).", verbosity_error, &
                              .true.)
            error = 1
            return
        end if

    end subroutine density_qn_sanity_check

    subroutine density_qn_set_solver_settings(solver_settings, settings)
        !
        ! this subroutine asks the solver to rebuild the Hessian information of the
        ! subsystem solver after rejected steps, since the objective function adds the
        ! rejected point to the history, which changes the approximate Hessian, raises
        ! the micro iteration limit, since the linear transformations of the
        ! approximate Hessian are cheap, and tells it whether the approximate Hessian
        ! of the QN method of the given density QN settings is symmetric
        !
        use opentrustregion_core, only: solver_settings_type

        type(solver_settings_type), intent(inout) :: solver_settings
        type(density_qn_settings_type), intent(in) :: settings

        ! rebuild the Hessian information after rejected steps
        solver_settings%refresh_hess = .true.

        ! converge the subsystem solver with the cheap approximate Hessian
        solver_settings%n_micro = density_qn_n_micro

        ! only the standard ARH method breaks the symmetry of the approximate Hessian
        solver_settings%hess_symm = settings%qn_method /= "arh"

    end subroutine density_qn_set_solver_settings

    subroutine invoke_density_qn_evaluate_dm_cs(evaluate_dm, dm, energy, settings, &
                                                error_origin, error, fock, v_coulomb, &
                                                v_exchange, v_nonlinear)
        !
        ! this subroutine calls the closed-shell density matrix evaluating function of
        ! density QN with the host context of its settings and tags its error with the
        ! origin of the function, counts an energy that is not a number as infinite and
        ! returns an error of its own with the origin of the object if the function
        ! returns a Fock matrix or a potential that is not finite at a finite energy,
        ! while an infinite energy, which rejects the point, leaves them unchecked,
        ! since the caller does not use them then
        !
        use opentrustregion_core, only: settings_type, verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
                                                 ieee_value, ieee_positive_inf

        procedure(density_qn_evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm
        real(rp), intent(in), target, contiguous :: dm(:, :)
        real(rp), intent(out) :: energy
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error
        real(rp), intent(out), optional, target, contiguous :: &
            fock(:, :), v_coulomb(:, :), v_exchange(:, :), v_nonlinear(:, :)

        logical :: finite

        ! call the density matrix evaluating function
        call evaluate_dm(dm, energy, fock, v_coulomb, v_exchange, v_nonlinear, error, &
                         settings%context)
        call add_error_origin(error, error_density_qn_evaluate_dm, settings)
        if (error /= 0) return

        ! check the result
        if (ieee_is_nan(energy)) energy = ieee_value(energy, ieee_positive_inf)
        if (.not. ieee_is_finite(energy)) return
        finite = .true.
        if (present(fock)) finite = finite .and. all(ieee_is_finite(fock))
        if (present(v_coulomb)) finite = finite .and. all(ieee_is_finite(v_coulomb))
        if (present(v_exchange)) finite = finite .and. all(ieee_is_finite(v_exchange))
        if (present(v_nonlinear)) finite = finite .and. all(ieee_is_finite(v_nonlinear))
        if (.not. finite) then
            call settings%log("Density matrix evaluating function returned values "// &
                              "that are not finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_density_qn_evaluate_dm_cs

    subroutine invoke_density_qn_evaluate_dm_os(evaluate_dm, dm, energy, settings, &
                                                error_origin, error, fock, v_coulomb, &
                                                v_exchange, v_nonlinear)
        !
        ! this subroutine calls the open-shell density matrix evaluating function of
        ! density QN with the host context of its settings and tags its error with the
        ! origin of the function, counts an energy that is not a number as infinite and
        ! returns an error of its own with the origin of the object if the function
        ! returns a Fock matrix or a potential that is not finite at a finite energy,
        ! while an infinite energy, which rejects the point, leaves them unchecked,
        ! since the caller does not use them then
        !
        use opentrustregion_core, only: settings_type, verbosity_error, add_error_origin
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
                                                 ieee_value, ieee_positive_inf

        procedure(density_qn_evaluate_dm_os_type), intent(in), pointer :: evaluate_dm
        real(rp), intent(in), target :: dm(:, :, :)
        real(rp), intent(out) :: energy
        class(settings_type), intent(in) :: settings
        integer(ip), intent(in) :: error_origin
        integer(ip), intent(out) :: error
        real(rp), intent(out), optional, target :: &
            fock(:, :, :), v_coulomb(:, :, :), v_exchange(:, :, :), v_nonlinear(:, :, :)

        logical :: finite

        ! call the density matrix evaluating function
        call evaluate_dm(dm, energy, fock, v_coulomb, v_exchange, v_nonlinear, error, &
                         settings%context)
        call add_error_origin(error, error_density_qn_evaluate_dm, settings)
        if (error /= 0) return

        ! check the result
        if (ieee_is_nan(energy)) energy = ieee_value(energy, ieee_positive_inf)
        if (.not. ieee_is_finite(energy)) return
        finite = .true.
        if (present(fock)) finite = finite .and. all(ieee_is_finite(fock))
        if (present(v_coulomb)) finite = finite .and. all(ieee_is_finite(v_coulomb))
        if (present(v_exchange)) finite = finite .and. all(ieee_is_finite(v_exchange))
        if (present(v_nonlinear)) finite = finite .and. all(ieee_is_finite(v_nonlinear))
        if (.not. finite) then
            call settings%log("Density matrix evaluating function returned values "// &
                              "that are not finite.", verbosity_error, .true.)
            error = 1
            call add_error_origin(error, error_origin, settings)
        end if

    end subroutine invoke_density_qn_evaluate_dm_os

    function obj_func_density_qn(self, kappa, error, context) result(energy)
        !
        ! this function defines the energy evaluation, which also adds the evaluated
        ! point with its Coulomb, exact-exchange and non-linear potentials to the
        ! history and records its step, unless its energy is not finite or it is the
        ! current point (a zero step), which the orbital update adds once the orbitals
        ! leave it, or a trial point added since the orbitals last moved, which its
        ! step identifies
        !
        use otr_common, only: max_orbital_rotation
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
                                                 ieee_positive_inf

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: energy

        integer(ip) :: n_ao, n_particle
        logical :: add_to_history
        real(rp), allocatable :: rot_dm_ao(:, :, :), rot_dm_hist(:, :, :), &
                                 v_coulomb_ao(:, :, :), v_exchange_ao(:, :, :), &
                                 v_nonlinear_ao(:, :, :), dm_triangle(:, :), &
                                 v_coulomb_triangle(:, :), v_exchange_triangle(:, :), &
                                 v_nonlinear_triangle(:, :)

        ! initialize error flag and energy in case of error
        error = 0
        energy = 0.0_rp

        ! a step which rotates a pair of orbitals by more than pi / 4 is rejected by an
        ! infinite energy without evaluating it
        if (any(abs(kappa) > max_orbital_rotation)) then
            energy = ieee_value(energy, ieee_positive_inf)
            return
        end if

        ! number of AOs and number of particles
        n_ao = self%orbitals%n_ao
        n_particle = self%orbitals%n_particle

        ! the point is added to the history only once the current point its step
        ! starts from has been evaluated, unless it is the current point (a zero step)
        ! or there already, which only depends on the step
        add_to_history = .not. self%evaluation_stale .and. sum(abs(kappa)) > 0.0_rp
        if (add_to_history) add_to_history = self%find_trial(kappa) == 0

        ! get rotated density matrix in the AO and history basis, of which only the
        ! triangles the history holds are kept in the latter, and only if the point is
        ! added to the history
        allocate(rot_dm_ao(n_ao, n_ao, n_particle), &
                 rot_dm_hist(self%n_hist, self%n_hist, n_particle))
        call self%rotate_trial(kappa, rot_dm_ao, rot_dm_hist, error)
        if (error /= 0) return
        if (add_to_history) allocate(dm_triangle, source=upper_to_triangle(rot_dm_hist))
        deallocate(rot_dm_hist)

        ! calculate mean-field energy
        allocate(v_coulomb_ao(n_ao, n_ao, n_particle), &
                 v_exchange_ao(n_ao, n_ao, n_particle), &
                 v_nonlinear_ao(n_ao, n_ao, n_particle))
        if (self%orbitals%n_particle == 1) then
            call invoke_density_qn_evaluate_dm_cs( &
                self%evaluate_dm_cs, rot_dm_ao(:, :, 1), energy, self%settings, &
                self%error_origin, error, v_coulomb=v_coulomb_ao(:, :, 1), &
                v_exchange=v_exchange_ao(:, :, 1), v_nonlinear=v_nonlinear_ao(:, :, 1))
        else
            call invoke_density_qn_evaluate_dm_os( &
                self%evaluate_dm_os, rot_dm_ao, energy, self%settings, &
                self%error_origin, error, v_coulomb=v_coulomb_ao, &
                v_exchange=v_exchange_ao, v_nonlinear=v_nonlinear_ao)
        end if
        if (error /= 0) return
        deallocate(rot_dm_ao)

        ! the point is only added to the history with a finite energy, since an energy
        ! that is not finite rejects the step, and if it is neither the current point
        ! nor there yet
        if (.not. (ieee_is_finite(energy) .and. add_to_history)) return

        ! add the point to the history, its potentials taken to the history basis in
        ! place and to its triangles one at a time, each freed once it is taken
        call self%to_history_basis(v_coulomb_ao)
        allocate(v_coulomb_triangle, source=upper_to_triangle(v_coulomb_ao))
        deallocate(v_coulomb_ao)
        call self%to_history_basis(v_exchange_ao)
        allocate(v_exchange_triangle, source=upper_to_triangle(v_exchange_ao))
        deallocate(v_exchange_ao)
        call self%to_history_basis(v_nonlinear_ao)
        allocate(v_nonlinear_triangle, source=upper_to_triangle(v_nonlinear_ao))
        deallocate(v_nonlinear_ao)
        call self%prepend(dm_triangle, v_coulomb_triangle, v_exchange_triangle, &
                          v_nonlinear_triangle, error, kappa)
        if (error /= 0) return
        self%model_stale = .true.

    end function obj_func_density_qn

    subroutine update_orbs_density_qn(self, kappa, func, grad, h_diag, hess_x_funptr, &
                                      error, context)
        !
        ! this function defines the energy, gradient, and Hessian diagonal evaluation
        ! and the Hessian linear transformation on the basis of augmented Roothaan-Hall
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common, only: hess_x_callback

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle, i_entry, i
        real(rp), allocatable :: fock_ao(:, :, :), v_coulomb_ao(:, :, :), &
                                 v_exchange_ao(:, :, :), v_nonlinear_ao(:, :, :), &
                                 triangle(:, :)
        real(rp), external :: dnrm2

        ! initialize error flag
        error = 0

        ! the step the solver took to the rotated orbitals relates the trust radius,
        ! which bounds the step in the trust-region metric, to a step length
        if (sum(abs(kappa)) > 0.0_rp .and. associated(self%state)) then
            if (self%state%step_size > 0.0_rp) self%step_norm_ratio = &
                dnrm2(size(kappa, kind=ip), kappa, 1_ip) / self%state%step_size
        end if

        ! evaluate at the rotated orbitals, or at the current ones if these have not
        ! been evaluated yet
        if ((sum(abs(kappa)) > 0.0_rp) .or. self%evaluation_stale) then
            ! number of AOs
            n_ao = self%orbitals%n_ao

            ! number of particles
            n_particle = self%orbitals%n_particle

            ! add the current point to the history if it has been evaluated and is not
            ! there yet
            if (.not. (self%evaluation_stale .or. self%current_in_history)) then
                call self%prepend(self%dm_current, self%v_coulomb, self%v_exchange, &
                                  self%v_nonlinear, error)
                if (error /= 0) return
                self%current_in_history = .true.
            end if

            ! history entry of the trial point the step leads to, if any
            i_entry = self%find_trial(kappa)

            ! the low-rank part of the model of the current orbitals is of no use once
            ! they move, so it is discarded before the evaluation at the rotated
            ! orbitals
            call self%discard_low_rank_hess_factors()

            ! rotate orbitals, which have not been evaluated until this succeeds, and
            ! keep their density matrix in the history basis; once the orbitals moved,
            ! the steps of the trial points no longer lead to them, and the new current
            ! point is in the history if it is one of them
            self%evaluation_stale = .true.
            call self%orbitals%rotate_orbitals(kappa, error)
            if (error /= 0) return
            if (sum(abs(kappa)) > 0.0_rp) then
                do i = 1, size(self%history, kind=ip)
                    if (allocated(self%history(i)%step)) &
                        deallocate(self%history(i)%step)
                end do
                self%current_in_history = i_entry /= 0
            end if
            self%dm_current = upper_to_triangle(self%history_dm())

            ! get energy, Fock matrix, Coulomb and exact-exchange potentials, and
            ! non-linear potential
            allocate(fock_ao(n_ao, n_ao, n_particle), &
                     v_coulomb_ao(n_ao, n_ao, n_particle), &
                     v_exchange_ao(n_ao, n_ao, n_particle), &
                     v_nonlinear_ao(n_ao, n_ao, n_particle))
            if (self%orbitals%n_particle == 1) then
                call invoke_density_qn_evaluate_dm_cs( &
                    self%evaluate_dm_cs, self%orbitals%dm_ao(:, :, 1), &
                    self%orbitals%energy, self%settings, self%error_origin, error, &
                    fock_ao(:, :, 1), v_coulomb_ao(:, :, 1), v_exchange_ao(:, :, 1), &
                    v_nonlinear_ao(:, :, 1))
            else
                call invoke_density_qn_evaluate_dm_os( &
                    self%evaluate_dm_os, self%orbitals%dm_ao, self%orbitals%energy, &
                    self%settings, self%error_origin, error, fock_ao, v_coulomb_ao, &
                    v_exchange_ao, v_nonlinear_ao)
            end if
            if (error /= 0) return

            ! calculate gradient, Hessian diagonal and static part of the Hessian from
            ! the Fock matrix, transformed in place to the basis the orbital object
            ! represents the density matrix in
            call self%to_orbital_basis(fock_ao)
            call self%orbitals%calculate_grad_h_diag(fock_ao)
            deallocate(fock_ao)

            ! Coulomb, exact-exchange and non-linear potentials in the history basis,
            ! which the history entry of a trial point already holds, each read into a
            ! triangle of its own before it replaces that of the current point
            if (i_entry /= 0) then
                allocate(triangle, mold=self%dm_current)
                call self%read_entry(i_entry, v_coulomb=triangle, error=error)
                if (error /= 0) return
                self%v_coulomb = triangle
                call self%read_entry(i_entry, v_exchange=triangle, error=error)
                if (error /= 0) return
                self%v_exchange = triangle
                call self%read_entry(i_entry, v_nonlinear=triangle, error=error)
                if (error /= 0) return
                self%v_nonlinear = triangle
                deallocate(triangle)
            else
                call self%to_history_basis(v_coulomb_ao)
                self%v_coulomb = upper_to_triangle(v_coulomb_ao)
                call self%to_history_basis(v_exchange_ao)
                self%v_exchange = upper_to_triangle(v_exchange_ao)
                call self%to_history_basis(v_nonlinear_ao)
                self%v_nonlinear = upper_to_triangle(v_nonlinear_ao)
            end if
            deallocate(v_coulomb_ao, v_exchange_ao, v_nonlinear_ao)

            ! assemble the approximate Hessian model from the history for the closed- or
            ! open-shell case
            if (self%orbitals%n_particle == 1) then
                call self%build_hess_model_cs(error)
            else
                call self%build_hess_model_os(error)
            end if
            if (error /= 0) return

            ! the rotated orbitals have been evaluated
            self%evaluation_stale = .false.
        end if

        ! set outputs
        func = self%orbitals%energy
        grad = self%orbitals%grad
        h_diag = self%orbitals%h_diag
        hess_x_funptr => hess_x_callback

    end subroutine update_orbs_density_qn

    subroutine build_hess_model_cs(self, error)
        !
        ! this subroutine assembles the closed-shell approximate Hessian model of the
        ! object from its history relative to the current point; without the response
        ! in the preconditioner, its packed columns stand for their coefficients
        ! (low_rank_columns)
        !
        use opentrustregion_core, only: add_error_origin

        class(density_qn_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        integer(ip) :: n_list, n_acc, n_acc_nonlinear
        real(rp), allocatable :: dm_cols(:, :), v_cols(:, :), dm_packed(:, :), &
                                 v_packed(:, :), a_coulomb(:, :), a_exchange(:, :), &
                                 chol(:, :), chol_nonlinear(:, :), partition(:, :, :)
        integer(ip), allocatable :: map(:), map_nonlinear(:)
        logical, allocatable :: keep_nonlinear(:)
        logical :: no_exchange, no_nonlinear

        ! initialize error flag
        error = 0

        ! discard the factors of the previous model before the columns of the new one
        ! are formed
        call self%discard_low_rank_hess_factors()

        ! partition of the current point into occupied and virtual space in the history
        ! basis, with which the differences are packed into parameters
        call self%ov_partition(partition, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! express the density matrix differences as history columns, which the whole
        ! build uses, while the columns of every potential below are formed, used and
        ! freed in turn
        n_list = size(self%history, kind=ip)
        call self%difference_columns(dm_quantity, dm_cols, error)
        if (error /= 0) return

        ! factorize the density-matrix-difference history for the linear part which
        ! resolves linear dependencies in the history; the coupling formulas below
        ! never need an explicit metric inverse since everything is expressed in the
        ! resulting orthonormalized basis via a single triangular solve
        call factorize_history(dm_cols, chol, map, n_acc)

        ! whether the exact-exchange and the non-linear potential vanish, so that the
        ! numbers of directions, and with them the columns of every block of
        ! directions, are known before any potential is formed; this is a property of
        ! the functional, without exact exchange or, for Hartree-Fock, without a
        ! non-linear part, which the current point decides for every point
        no_exchange = all(self%v_exchange == 0.0_rp)
        no_nonlinear = all(self%v_nonlinear == 0.0_rp)

        ! factorize the density-matrix-difference history again for the non-linear (XC)
        ! part, which is kept apart from the linear one, restricted to the entries
        ! within the window of the trust radius, since its response is a secant whose
        ! error grows with the step length, and to none without a non-linear response,
        ! as for Hartree-Fock, so that the system is omitted like the exact-exchange
        ! term of a functional without exact exchange
        allocate(keep_nonlinear, &
                 source=history_step_mask(dm_cols, self%history_window()) .and. &
                 .not. no_nonlinear)
        call factorize_history(dm_cols, chol_nonlinear, map_nonlinear, &
                               n_acc_nonlinear, keep_nonlinear)

        ! MS-SR1
        if (self%settings%qn_method == "ms_sr1") then
            ! numbers of the linear directions, of the Coulomb and, with exact
            ! exchange, the exact-exchange term, and of the non-linear directions,
            ! which fix the columns of every block; every potential below is formed,
            ! used for its A = S^T Y, packed and stored in turn, the Coulomb potential
            ! last although its directions come first: the density matrix difference
            ! columns are freed once the last potential has its A, before its packing,
            ! which in the open shell is by far the largest for the Coulomb potential,
            ! and the closed shell keeps the same order
            self%n_linear_dirs = merge(1_ip, 2_ip, no_exchange) * n_acc
            self%n_nonlinear_dirs = n_acc_nonlinear

            ! non-linear part: kept on its own system so that it contracts against its
            ! own inverse and the exact linear secant relationship is not averaged with
            ! the approximate one; its directions come behind the linear ones
            call self%difference_columns(nonlinear_quantity, v_cols, error)
            if (error /= 0) return
            call get_ms_a_inv(dm_cols, v_cols, map_nonlinear, chol_nonlinear, &
                              self%a_inv_comb, self%settings, error)
            call add_error_origin(error, self%error_origin, self%settings)
            if (error /= 0) return
            call self%low_rank_columns(nonlinear_quantity, v_cols, partition, v_packed)
            deallocate(v_cols)
            call self%store_low_rank_dirs(nonlinear_potential_dirs_block, v_packed, &
                                          map_nonlinear, chol_nonlinear)
            deallocate(v_packed)

            ! A = S^T Y of the exact-exchange potential and its directions, behind
            ! those of the Coulomb term among the linear ones, both only with exact
            ! exchange
            allocate(a_coulomb(n_list, n_list), a_exchange(n_list, n_list))
            if (no_exchange) then
                a_exchange = 0.0_rp
            else
                call self%difference_columns(exchange_quantity, v_cols, error)
                if (error /= 0) return
                call build_a_part(dm_cols, v_cols, a_exchange)
                call self%low_rank_columns(exchange_quantity, v_cols, partition, &
                                           v_packed)
                deallocate(v_cols)
                call self%store_low_rank_dirs(linear_potential_dirs_block, v_packed, &
                                              map, chol, n_acc)
                deallocate(v_packed)
            end if

            ! A = S^T Y of the Coulomb potential, the last use of the density matrix
            ! difference columns, and its directions, the first linear ones
            call self%difference_columns(coulomb_quantity, v_cols, error)
            if (error /= 0) return
            call build_a_part(dm_cols, v_cols, a_coulomb)
            deallocate(dm_cols)
            call self%low_rank_columns(coulomb_quantity, v_cols, partition, v_packed)
            deallocate(v_cols)
            call self%store_low_rank_dirs(linear_potential_dirs_block, v_packed, map, &
                                          chol)
            deallocate(v_packed)

            ! linear part: the difference of a Coulomb and an exact-exchange
            ! multisecant term, each exact since Coulomb and exact exchange are linear
            ! in the density matrix, and each bounded by its kernel, which is positive
            ! semidefinite, unlike the linear kernel itself
            call get_ms_jk_inv(a_coulomb, a_exchange, no_exchange, map, chol, &
                               self%a_inv, self%settings, error)
            call add_error_origin(error, self%error_origin, self%settings)
            if (error /= 0) return
        ! ARH and related methods
        else
            ! construct A = S^T Y for the non-linear system from the differences of the
            ! non-linear potential, congruence-transformed into its own orthonormalized
            ! S-basis
            call self%difference_columns(nonlinear_quantity, v_cols, error)
            if (error /= 0) return
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") self%a_sym_nonlinear = &
                build_a_transformed(dm_cols, v_cols, map_nonlinear, chol_nonlinear)

            ! store the non-linear potential difference directions, rebased into the
            ! orthonormalized S-basis of their system, which subspace-projected
            ! multisecant does not use
            self%n_linear_dirs = n_acc
            self%n_nonlinear_dirs = n_acc_nonlinear
            if (self%settings%qn_method /= "ms_sp") then
                call self%low_rank_columns(nonlinear_quantity, v_cols, partition, &
                                           v_packed)
                call self%store_low_rank_dirs(nonlinear_potential_dirs_block, &
                                              v_packed, map_nonlinear, chol_nonlinear)
                deallocate(v_packed)
            end if
            deallocate(v_cols)

            ! construct A = S^T Y for the linear system from the linear potential, the
            ! difference of the Coulomb and the exact-exchange potential, which the ARH
            ! family takes, and store its directions likewise
            call self%difference_columns(linear_quantity, v_cols, error)
            if (error /= 0) return
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") &
                self%a_sym = build_a_transformed(dm_cols, v_cols, map, chol)
            if (self%settings%qn_method /= "ms_sp") then
                call self%low_rank_columns(linear_quantity, v_cols, partition, v_packed)
                call self%store_low_rank_dirs(linear_potential_dirs_block, v_packed, &
                                              map, chol)
                deallocate(v_packed)
            end if
            deallocate(v_cols)

            ! store the density matrix difference directions of both systems, rebased
            ! into their orthonormalized S-basis, the density matrix differences packed
            ! only here, where they are used
            call self%low_rank_columns(dm_quantity, dm_cols, partition, dm_packed)
            deallocate(dm_cols)
            call self%store_low_rank_dirs(dm_dirs_block, dm_packed, map, chol)
            call self%store_low_rank_dirs(dm_nonlinear_dirs_block, dm_packed, &
                                          map_nonlinear, chol_nonlinear)
            deallocate(dm_packed)
        end if

        ! without the response in the preconditioner, the Hessian linear transformation
        ! packs with the partition, if there is one
        if (self%settings%precond_hess == "static") &
            call move_alloc(partition, self%partition)

        ! assemble the coupling of the low-rank (response) part of the approximate
        ! Hessian
        call self%get_low_rank_hess_factors()

        ! the model now reflects the whole history
        self%model_stale = .false.

    end subroutine build_hess_model_cs

    subroutine build_hess_model_os(self, error)
        !
        ! this subroutine assembles the open-shell approximate Hessian model of the
        ! object from its history relative to the current point; without the response
        ! in the preconditioner, its packed columns stand for their coefficients
        ! (low_rank_columns)
        !
        use opentrustregion_core, only: add_error_origin
        use otr_common, only: channel_rows

        class(density_qn_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        integer(ip) :: n_list, n_acc1, n_acc2, n_acc_nl, n_acc1_nl, n_acc2_nl, i_spin
        integer(ip), allocatable :: map1(:), map2(:), map_comb(:), map_nl(:), &
                                    map1_nl(:), map2_nl(:), map_comb_nl(:), &
                                    history_rows(:, :), packed_rows(:, :)
        logical, allocatable :: keep_nonlinear(:)
        logical :: no_exchange, no_nonlinear
        real(rp), allocatable :: &
            dm_cols(:, :), v_cols(:, :), dm_cols1(:, :), dm_cols2(:, :), &
            dm_packed(:, :), v_packed(:, :), v_same_spin_packed(:, :), &
            v_opposite_spin_packed(:, :), raw(:, :), a_coulomb(:, :), &
            a_exchange(:, :), a_same_spin(:, :), a_opposite_spin(:, :), chol1(:, :), &
            chol2(:, :), chol1_nl(:, :), chol2_nl(:, :), chol_comb(:, :), &
            chol_comb_nl(:, :), chol_nl(:, :), partition(:, :, :)

        ! initialize error flag
        error = 0

        ! discard the factors of the previous model before the columns of the new one
        ! are formed
        call self%discard_low_rank_hess_factors()

        ! number of history entries and rows of the particle channels in the history
        ! and packed columns, which, without the response in the preconditioner, hold
        ! the coefficients of every particle channel one after the other
        n_list = size(self%history, kind=ip)
        allocate(history_rows, source=self%history_channel_rows())
        if (self%settings%precond_hess /= "static") then
            allocate(packed_rows, source=self%packed_channel_rows())
        else
            allocate(packed_rows, &
                     source=channel_rows(spread(n_list * 2 * n_quantities, 1, 2)))
        end if

        ! partition of the current point into occupied and virtual space in the history
        ! basis, with which the differences are packed into parameters
        call self%ov_partition(partition, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! express the density matrix differences as history columns, which the whole
        ! build uses, while the columns of every potential below are formed, used and
        ! freed in turn, and copy the rows of the individual spin channels, which are
        ! factorized per channel
        call self%difference_columns(dm_quantity, dm_cols, error)
        if (error /= 0) return
        allocate(dm_cols1, source=dm_cols(history_rows(1, 1):history_rows(2, 1), :))
        allocate(dm_cols2, source=dm_cols(history_rows(1, 2):history_rows(2, 2), :))

        ! factorize the density-matrix-difference history once per channel which
        ! resolves linear dependencies in the history; the coupling formulas below
        ! never need an explicit metric inverse since everything is expressed in the
        ! resulting orthonormalized basis via a single triangular solve; the two
        ! channels never mix in this factorization (the metric itself is block-diagonal
        ! across channels), so they are factorized independently and then combined into
        ! one block-diagonal (chol, map) pair wherever the coupled methods or the
        ! linear multisecant system need to act on both channels together
        call factorize_history(dm_cols1, chol1, map1, n_acc1)
        call factorize_history(dm_cols2, chol2, map2, n_acc2)
        call combine_channels(chol1, map1, chol2, map2, n_list, chol_comb, map_comb)

        ! whether the exact-exchange and the non-linear potential vanish, so that the
        ! numbers of directions, and with them the columns of every block of
        ! directions, are known before any potential is formed; this is a property of
        ! the functional, without exact exchange or, for Hartree-Fock, without a
        ! non-linear part, which the current point decides for every point
        no_exchange = all(self%v_exchange == 0.0_rp)
        no_nonlinear = all(self%v_nonlinear == 0.0_rp)

        ! select the history entries within the window of the trust radius for the
        ! non-linear potential, and none without a non-linear response, as for
        ! Hartree-Fock: the non-linear potential is kept separate from the Coulomb and
        ! exact-exchange potentials, since the latter are exact at any distance from
        ! the current density and therefore take the full history, while the non-linear
        ! one describes a drifting Hessian and is fitted only to the selected entries
        allocate(keep_nonlinear, &
                 source=history_step_mask(dm_cols, self%history_window()) .and. &
                 .not. no_nonlinear)

        ! MS-SR1
        if (self%settings%qn_method == "ms_sr1") then
            ! the non-linear response mixes both channels at once, so the non-linear
            ! part needs its own, separate combined-flat factorization of the history
            ! within the window of the trust radius
            call factorize_history(dm_cols, chol_nl, map_nl, n_acc_nl, keep_nonlinear)
            deallocate(dm_cols1, dm_cols2)

            ! numbers of the linear directions, of the Coulomb and, with exact
            ! exchange, the exact-exchange term, and of the non-linear directions,
            ! which fix the columns of every block; every potential below is formed,
            ! used for its A = S^T Y, packed and stored in turn, the Coulomb potential
            ! last although its directions come first: the density matrix difference
            ! columns are freed once the last potential has its A, before its packing,
            ! which is by far the largest for the Coulomb potential, packed into both
            ! channels from either
            self%n_linear_dirs = merge(1_ip, 2_ip, no_exchange) * size(map_comb)
            self%n_nonlinear_dirs = n_acc_nl

            ! non-linear part: kept on its own system so that it contracts against its
            ! own inverse and the exact linear secant relationship is not averaged with
            ! the approximate one, spin-combined; its potential differences need no
            ! channel-splitting, and their directions come behind the linear ones
            call self%difference_columns(nonlinear_quantity, v_cols, error)
            if (error /= 0) return
            call get_ms_a_inv(dm_cols, v_cols, map_nl, chol_nl, self%a_inv_comb, &
                              self%settings, error)
            call add_error_origin(error, self%error_origin, self%settings)
            if (error /= 0) return
            call self%low_rank_columns(nonlinear_quantity, v_cols, partition, v_packed)
            deallocate(v_cols)
            call self%store_low_rank_dirs(nonlinear_potential_dirs_block, v_packed, &
                                          map_nl, chol_nl)
            deallocate(v_packed)

            ! A = S^T Y of the exact-exchange potential of every channel's density
            ! difference, which acts on that channel only, and its directions, split
            ! into the channels of their density differences, behind those of the
            ! Coulomb term among the linear ones, both only with exact exchange
            if (no_exchange) then
                allocate(a_exchange(2 * n_list, 2 * n_list))
                a_exchange = 0.0_rp
            else
                call self%difference_columns(exchange_quantity, v_cols, error)
                if (error /= 0) return
                allocate(a_exchange, source=channel_products( &
                    dm_cols, v_cols, history_rows, .true., .false.))
                call self%low_rank_columns(exchange_quantity, v_cols, partition, &
                                           v_packed)
                deallocate(v_cols)
                allocate(raw, source=channel_split_columns(v_packed, packed_rows))
                deallocate(v_packed)
                call self%store_low_rank_dirs(linear_potential_dirs_block, raw, &
                                              map_comb, chol_comb, &
                                              size(map_comb, kind=ip))
                deallocate(raw)
            end if

            ! A = S^T Y of the Coulomb potential of the alpha and beta density
            ! differences, which acts on both channels, the last use of the density
            ! matrix difference columns, and the packed Coulomb potentials of the alpha
            ! and the beta density differences in both channels, side by side, as the
            ! first linear directions; the history basis is shared by both channels, so
            ! that a potential can be packed into either
            call self%difference_columns(coulomb_quantity, v_cols, error)
            if (error /= 0) return
            allocate( &
                a_coulomb, &
                source=channel_products(dm_cols, v_cols, history_rows, .true., .true.))
            deallocate(dm_cols)
            allocate(raw(packed_rows(2, 2), 2 * n_list))
            do i_spin = 1, 2
                call self%low_rank_columns(coulomb_quantity, v_cols, partition, &
                                           v_packed, [i_spin, i_spin])
                raw(:, (i_spin - 1) * n_list + 1:i_spin * n_list) = v_packed
                deallocate(v_packed)
            end do
            deallocate(v_cols)
            call self%store_low_rank_dirs(linear_potential_dirs_block, raw, map_comb, &
                                          chol_comb)
            deallocate(raw)

            ! linear part: spin-separated, which is exact since Coulomb and exact
            ! exchange are linear in the density matrix, and the difference of a
            ! Coulomb and an exact-exchange multisecant term, each bounded by its
            ! kernel, which is positive semidefinite, unlike the linear kernel itself
            call get_ms_jk_inv(a_coulomb, a_exchange, no_exchange, map_comb, &
                               chol_comb, self%a_inv, self%settings, error)
            call add_error_origin(error, self%error_origin, self%settings)
            if (error /= 0) return
        ! ARH and related methods
        else
            ! per-channel factorization of the history within the window of the trust
            ! radius for the non-linear system; both channels are screened on the step
            ! length of the whole density matrix rather than on their own channel's,
            ! since the non-linear potential of either channel is a functional of both
            ! spin densities and its staleness is therefore set by the total step
            call factorize_history(dm_cols1, chol1_nl, map1_nl, n_acc1_nl, &
                                   keep_nonlinear)
            call factorize_history(dm_cols2, chol2_nl, map2_nl, n_acc2_nl, &
                                   keep_nonlinear)
            call combine_channels(chol1_nl, map1_nl, chol2_nl, map2_nl, n_list, &
                                  chol_comb_nl, map_comb_nl)
            deallocate(dm_cols1, dm_cols2)

            ! construct A = S^T Y of the non-linear system from the differences of the
            ! non-linear potential, congruence-transformed into its own combined
            ! orthonormalized S-basis
            call self%difference_columns(nonlinear_quantity, v_cols, error)
            if (error /= 0) return
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") &
                self%a_sym_nonlinear = build_a_block_nonlinear_os( &
                    dm_cols, v_cols, history_rows, map_comb_nl, chol_comb_nl)

            ! store the non-linear potential difference directions per channel, which
            ! has no opposite-spin counterpart, rebased into the S-basis of their
            ! system, which subspace-projected multisecant does not use
            self%n_linear_dirs = size(map_comb)
            self%n_nonlinear_dirs = size(map_comb_nl)
            if (self%settings%qn_method /= "ms_sp") then
                call self%low_rank_columns(nonlinear_quantity, v_cols, partition, &
                                           v_packed)
                allocate(raw, source=channel_split_columns(v_packed, packed_rows))
                deallocate(v_packed)
                call self%store_low_rank_dirs(nonlinear_potential_dirs_block, raw, &
                                              map_comb_nl, chol_comb_nl)
                deallocate(raw)
            end if
            deallocate(v_cols)

            ! the linear potential of every channel, its own Coulomb minus
            ! exact-exchange potential (same-spin), and the Coulomb potential of the
            ! other channel (opposite-spin) and, for subspace-projected multisecant and
            ! multisecant PSB, their A = S^T Y within and across the channels; the
            ! history basis is shared by both channels, so that a potential can be
            ! packed into the other; unless subspace-projected multisecant, which does
            ! not use them, their packed columns are stored channel-combined as the
            ! linear potential difference directions, rebased into the S-basis of their
            ! system
            call self%difference_columns(coulomb_quantity, v_cols, error)
            if (error /= 0) return
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") &
                allocate(a_opposite_spin, source=channel_products( &
                    dm_cols, v_cols, history_rows, .false., .true.))
            if (self%settings%qn_method /= "ms_sp") &
                call self%low_rank_columns(coulomb_quantity, v_cols, partition, &
                                           v_opposite_spin_packed, [2_ip, 1_ip])
            deallocate(v_cols)
            call self%difference_columns(linear_quantity, v_cols, error)
            if (error /= 0) return
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") &
                allocate(a_same_spin, source=channel_products( &
                    dm_cols, v_cols, history_rows, .true., .false.))
            if (self%settings%qn_method /= "ms_sp") then
                call self%low_rank_columns(linear_quantity, v_cols, partition, &
                                           v_same_spin_packed)
                deallocate(v_cols)
                allocate(raw, source=channel_combined_columns( &
                    v_same_spin_packed, v_opposite_spin_packed, packed_rows))
                deallocate(v_same_spin_packed, v_opposite_spin_packed)
                call self%store_low_rank_dirs(linear_potential_dirs_block, raw, &
                                              map_comb, chol_comb)
                deallocate(raw)
            else
                deallocate(v_cols)
            end if

            ! store the density matrix difference directions of both systems per
            ! channel, rebased into the S-basis of their system, the density matrix
            ! differences packed only here, where they are used
            call self%low_rank_columns(dm_quantity, dm_cols, partition, dm_packed)
            deallocate(dm_cols)
            allocate(raw, source=channel_split_columns(dm_packed, packed_rows))
            deallocate(dm_packed)
            call self%store_low_rank_dirs(dm_dirs_block, raw, map_comb, chol_comb)
            call self%store_low_rank_dirs(dm_nonlinear_dirs_block, raw, map_comb_nl, &
                                          chol_comb_nl)
            deallocate(raw)

            ! construct A = S^T Y for the linear system, congruence-transformed into
            ! its own combined orthonormalized S-basis
            if (self%settings%qn_method == "ms_sp" .or. &
                self%settings%qn_method == "ms_psb") &
                self%a_sym = build_a_block_linear_os(a_same_spin, a_opposite_spin, &
                                                     map_comb, chol_comb)
        end if

        ! without the response in the preconditioner, the Hessian linear transformation
        ! packs with the partition, if there is one
        if (self%settings%precond_hess == "static") &
            call move_alloc(partition, self%partition)

        ! assemble the coupling of the low-rank (response) part of the approximate
        ! Hessian
        call self%get_low_rank_hess_factors()

        ! the model now reflects the whole history
        self%model_stale = .false.

    end subroutine build_hess_model_os

    subroutine rebuild_stale_hess_model(self, error)
        !
        ! this subroutine rebuilds the approximate Hessian model of the object if the
        ! objective function has added points to the history since it was last
        ! assembled, so that the Hessian linear transformation and the preconditioner
        ! always use the whole history
        !
        class(density_qn_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        ! nothing to rebuild if the model reflects the whole history
        if (.not. self%model_stale) return

        ! rebuild model for the closed- or open-shell case
        if (self%orbitals%n_particle == 1) then
            call self%build_hess_model_cs(error)
        else
            call self%build_hess_model_os(error)
        end if

    end subroutine rebuild_stale_hess_model

    subroutine hess_x_density_qn(self, x, hess_x, error, context)
        !
        ! this function defines the Hessian linear transformation on the basis of
        ! augmented Roothaan-Hall and related methods
        !
        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        real(rp), allocatable :: eig_x(:), eig_hess_x(:)

        ! initialize error flag
        error = 0

        ! rebuild the approximate Hessian model if it is stale
        call self%rebuild_stale_hess_model(error)
        if (error /= 0) return

        ! without the response in the preconditioner, the response part is formed from
        ! the history in the parameter basis, in which the static part is applied
        if (self%settings%precond_hess == "static") then
            hess_x = self%hess_x_static(x)
            call add_history_response(error)
        ! the diagonal approximation and the exponential sum only enter the
        ! preconditioner, so that the static part itself is applied in the parameter
        ! basis, in which they leave the directions, together with the response part
        else if (self%orbitals%settings%static_hess_eigen == "diagonal" .or. &
                 self%orbitals%settings%static_hess_eigen == "exponential_sum") then
            hess_x = self%hess_x_static(x)
            call add_response(x, hess_x)
        else
            ! the static part is diagonal in its exact eigenbasis, so that the vector
            ! is rotated into it, scaled by the eigenvalue pairs, given the response
            ! part and rotated back
            allocate(eig_x, source=self%orbitals%rotate_to_hess_eigenbasis(x))
            allocate(eig_hess_x, source=self%orbitals%get_hess_eigval_pairs() * eig_x)
            call add_response(eig_x, eig_hess_x)
            hess_x = self%orbitals%rotate_from_hess_eigenbasis(eig_hess_x)
        end if

    contains

        subroutine add_response(vector, product)
            !
            ! this subroutine adds the response part to the product of a vector, both
            ! in the packed parameters of the eigenbasis of the static part or, without
            ! the response in the preconditioner, given by their coefficients over the
            ! history differences, in which the low-rank factors express it as
            ! expansion * coupling * projection^T, already carrying both the projection
            ! onto the non-redundant subspace (trivial in the MO basis) and the scaling
            ! applied to the static part, the projection directions being the expansion
            ! directions where they are not held apart
            !
            real(rp), intent(in) :: vector(:)
            real(rp), intent(inout) :: product(:)

            integer(ip) :: n_param, n_dirs
            real(rp), allocatable :: projected(:), coupled(:)
            external :: dgemv

            ! nothing to add without a low-rank part
            if (.not. allocated(self%coupling_matrix)) return

            ! number of parameters and directions
            n_param = size(vector, kind=ip)
            n_dirs = size(self%expansion_dirs, 2)

            ! product += E C P^T vector
            allocate(projected(n_dirs), coupled(n_dirs))
            if (allocated(self%projection_dirs)) then
                call dgemv("T", n_param, n_dirs, 1.0_rp, self%projection_dirs, &
                           n_param, vector, 1_ip, 0.0_rp, projected, 1_ip)
            else
                call dgemv("T", n_param, n_dirs, 1.0_rp, self%expansion_dirs, n_param, &
                           vector, 1_ip, 0.0_rp, projected, 1_ip)
            end if
            call dgemv("N", n_dirs, n_dirs, 1.0_rp, self%coupling_matrix, n_dirs, &
                       projected, 1_ip, 0.0_rp, coupled, 1_ip)
            call dgemv("N", n_param, n_dirs, 1.0_rp, self%expansion_dirs, n_param, &
                       coupled, 1_ip, 1.0_rp, product, 1_ip)

        end subroutine add_response

        subroutine add_history_response(error)
            !
            ! this subroutine adds the response part to the product of the vector, both
            ! in the parameter basis, from the coefficients of its directions over the
            ! differences of the quantities of the history entries from the current
            ! point: the dot products of the packed differences with the vector are the
            ! inner products of the differences with the adjoint of the packing applied
            ! to it, and the combination of the packed differences by the coefficients
            ! of the response part is the packed combination of the differences, so
            ! that the history is read twice, every difference is formed one quantity
            ! of one entry at a time, only for the quantities and channels the
            ! directions combine, and a single matrix is packed
            !
            integer(ip), intent(out) :: error

            integer(ip) :: n_tri, n_particle, n_list, n_coeffs, i, q, c, s
            logical, allocatable :: projected_used(:, :, :), expanded_used(:, :, :)
            real(rp), allocatable :: adjoint(:, :), differences(:, :), packed(:, :)
            real(rp), allocatable, target :: coeffs_x(:), weights(:), combination(:, :)
            real(rp), pointer, contiguous :: history_x(:, :, :, :), &
                                             history_weights(:, :, :, :), combined(:, :)
            real(rp), external :: ddot
            external :: daxpy

            ! initialize error flag
            error = 0

            ! nothing to add without a low-rank part
            if (.not. allocated(self%coupling_matrix)) return

            ! size of the triangle of a matrix in the history basis and numbers of
            ! particle channels, history entries and coefficients
            n_tri = self%n_hist * (self%n_hist + 1) / 2
            n_particle = self%orbitals%n_particle
            n_list = size(self%history, kind=ip)
            n_coeffs = size(self%expansion_dirs, 1, kind=ip)

            ! source channels, quantities and particle channels whose differences the
            ! projection and the expansion directions combine
            allocate(expanded_used, source=used_coefficients(self%expansion_dirs))
            allocate(projected_used, source=expanded_used)
            if (allocated(self%projection_dirs)) &
                projected_used = used_coefficients(self%projection_dirs)

            ! dot products of the packed differences with the vector, as inner products
            ! of the differences with the adjoint of the packing applied to it, as
            ! coefficients of the history differences
            allocate(adjoint, source=self%pack_adjoint(x))
            allocate(coeffs_x(n_coeffs), differences(n_tri, n_particle))
            history_x(1:n_list, 1:n_particle, 1:n_quantities, 1:n_particle) => coeffs_x
            history_x = 0.0_rp
            do i = 1, n_list
                do q = 1, n_quantities
                    if (.not. any(projected_used(:, q, :))) cycle
                    call self%read_difference(i, q, differences, error)
                    if (error /= 0) return
                    do c = 1, n_particle
                        do s = 1, n_particle
                            if (projected_used(s, q, c)) history_x(i, s, q, c) = ddot( &
                                n_tri, differences(:, s), 1_ip, adjoint(:, c), 1_ip)
                        end do
                    end do
                end do
            end do
            deallocate(adjoint)

            ! weights of the history differences in the response part
            allocate(weights(n_coeffs))
            weights = 0.0_rp
            call add_response(coeffs_x, weights)
            deallocate(coeffs_x)

            ! combine the history differences of every particle channel by their
            ! weights and pack the combination into the product
            allocate(combination(n_tri * n_particle, 1))
            combined(1:n_tri, 1:n_particle) => combination(:, 1)
            combined = 0.0_rp
            history_weights(1:n_list, 1:n_particle, 1:n_quantities, 1:n_particle) => &
                weights
            do i = 1, n_list
                do q = 1, n_quantities
                    if (.not. any(expanded_used(:, q, :))) cycle
                    call self%read_difference(i, q, differences, error)
                    if (error /= 0) return
                    do c = 1, n_particle
                        do s = 1, n_particle
                            if (expanded_used(s, q, c)) call daxpy( &
                                n_tri, history_weights(i, s, q, c), differences(:, s), &
                                1_ip, combined(:, c), 1_ip)
                        end do
                    end do
                end do
            end do
            deallocate(differences, weights)
            call self%pack_differences(combination, self%partition, packed)
            hess_x = hess_x + packed(:, 1)

        end subroutine add_history_response

        function used_coefficients(coeffs) result(used)
            !
            ! this function returns for every source channel, quantity and particle
            ! channel whether any of the given directions has a coefficient for its
            ! history differences
            !
            real(rp), intent(in) :: coeffs(:, :)
            logical, allocatable :: used(:, :, :)

            integer(ip) :: n_particle

            ! number of particle channels
            n_particle = self%orbitals%n_particle

            ! a coefficient of any entry in any direction
            used = any(any(reshape(coeffs /= 0.0_rp, [ &
                size(self%history, kind=ip), n_particle, n_quantities, n_particle, &
                size(coeffs, 2, kind=ip)]), dim=5), dim=1)

        end function used_coefficients

    end subroutine hess_x_density_qn

    subroutine inv_hess_x_density_qn(self, x, inv_hess_x, error, level_shift)
        !
        ! this subroutine applies the exact inverse of the approximate Hessian to a
        ! vector, optionally level-shifted as (G - level_shift*I)^-1; G is the static
        ! part D plus the low-rank correction which is inverted using the
        ! Sherman-Morrison-Woodbury identity written as
        !
        !     (D + E C P^T)^-1 = D^-1 - D^-1 E (I + C P^T D^-1 E)^-1 C P^T D^-1
        !
        ! with E the expansion directions, P the projection directions and C the
        ! coupling matrix, applied in the eigenbasis of the static part; for the
        ! diagonal approximation of the static part, D is its diagonal, whose
        ! eigenbasis is the parameter basis itself, so that the inverse is that of the
        ! approximate Hessian with the static part replaced by its diagonal, and for
        ! the exponential sum, D^-1 is the sum, applied in the parameter basis as well;
        ! it needs the response in the preconditioner, without which the directions are
        ! only their coefficients
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: inv_hess_x(:)
        integer(ip), intent(out) :: error
        real(rp), intent(in), optional :: level_shift

        integer(ip) :: n_param, n_dirs
        real(rp) :: mu
        real(rp), allocatable :: scaled_x(:), correction(:)

        ! initialize error flag
        error = 0

        ! rebuild the approximate Hessian model if it is stale; every build which needs
        ! the eigendecomposition of the static part for the directions refreshes it,
        ! which only changes together with the model, and the exponential sum is
        ! refreshed here
        call self%rebuild_stale_hess_model(error)
        if (error /= 0) return
        call self%orbitals%refresh_hess_eigen(error)
        if (error /= 0) return

        ! an absent level shift gives the plain inverse of the approximate Hessian
        mu = 0.0_rp
        if (present(level_shift)) mu = level_shift

        ! rotate x into the static-Hessian eigenbasis and apply the level-shifted D^-1
        allocate(scaled_x, source=self%orbitals%apply_static_inverse( &
            self%orbitals%rotate_to_hess_eigenbasis(x), mu))

        ! fall back to the static part alone if there is no low-rank correction
        if (.not. allocated(self%coupling_matrix)) then
            inv_hess_x = self%orbitals%rotate_from_hess_eigenbasis(scaled_x)
            return
        end if

        ! get parameters
        n_param = size(x)
        n_dirs = size(self%expansion_dirs, 2)

        ! apply the low-rank correction with the directions, which are held in the
        ! eigenbasis of the static part, the projection directions being the expansion
        ! directions where they are not held apart, as for every method but standard
        ! ARH
        if (allocated(self%projection_dirs)) then
            call apply_correction(self%expansion_dirs, self%projection_dirs)
        else
            call apply_correction(self%expansion_dirs, self%expansion_dirs)
        end if
        if (error /= 0) return

        ! result = D^-1 x - correction, rotated back out of the eigenbasis
        inv_hess_x = self%orbitals%rotate_from_hess_eigenbasis(scaled_x - correction)

    contains

        subroutine apply_correction(eig_expansion_dirs, eig_projection_dirs)
            !
            ! this subroutine computes the low-rank correction D^-1 E (I + C P^T D^-1
            ! E)^-1 C P^T D^-1 x from the expansion and projection directions in the
            ! eigenbasis of the static part
            !
            real(rp), intent(in) :: eig_expansion_dirs(:, :), eig_projection_dirs(:, :)

            integer(ip) :: j, info
            character(len=300) :: msg
            real(rp), allocatable :: dirs_overlap(:, :), bracket_matrix(:, :), &
                                     projected_x(:), bracket_rhs(:), bracket_solution(:)
            integer(ip), allocatable :: ipiv(:)
            external :: dgemv, dgemm, dgesv

            ! projected_x = P^T D^-1 x
            allocate(projected_x(n_dirs))
            call dgemv("T", n_param, n_dirs, 1.0_rp, eig_projection_dirs, n_param, &
                       scaled_x, 1_ip, 0.0_rp, projected_x, 1_ip)

            ! dirs_overlap = P^T D^-1 E
            allocate(dirs_overlap, source=self%dirs_overlap(mu))

            ! solve (I + C * P^T D^-1 E) bracket_solution = C * projected_x
            allocate(bracket_matrix(n_dirs, n_dirs))
            call dgemm("N", "N", n_dirs, n_dirs, n_dirs, 1.0_rp, self%coupling_matrix, &
                       n_dirs, dirs_overlap, n_dirs, 0.0_rp, bracket_matrix, n_dirs)
            do j = 1, n_dirs
                bracket_matrix(j, j) = bracket_matrix(j, j) + 1.0_rp
            end do
            allocate(bracket_rhs(n_dirs))
            call dgemv("N", n_dirs, n_dirs, 1.0_rp, self%coupling_matrix, n_dirs, &
                       projected_x, 1_ip, 0.0_rp, bracket_rhs, 1_ip)
            allocate(bracket_solution(n_dirs), ipiv(n_dirs))
            bracket_solution = bracket_rhs
            call dgesv(n_dirs, 1_ip, bracket_matrix, n_dirs, ipiv, bracket_solution, &
                       n_dirs, info)
            if (info /= 0) then
                write(msg, '(A, I0)') "Level-shifted approximate Hessian is "// &
                    "singular: Error in DGESV, info = ", info
                call self%settings%log(msg, verbosity_error, .true.)
                error = 1
                call add_error_origin(error, self%error_origin, self%settings)
                return
            end if

            ! correction = D^-1 E bracket_solution
            allocate(correction(n_param))
            call dgemv("N", n_param, n_dirs, 1.0_rp, eig_expansion_dirs, n_param, &
                       bracket_solution, 1_ip, 0.0_rp, correction, 1_ip)
            correction = self%orbitals%apply_static_inverse(correction, mu)

        end subroutine apply_correction

    end subroutine inv_hess_x_density_qn

    subroutine inv_pd_hess_x_density_qn(self, x, inv_hess_x, error)
        !
        ! this subroutine applies the inverse of a positive-definite counterpart of the
        ! approximate Hessian to a vector; with E the expansion directions, C the
        ! coupling matrix and D the static part with its eigenvalues replaced by their
        ! floored magnitudes, as in the positive-definite preconditioner of the orbital
        ! basis, the approximate Hessian becomes
        !
        !     D + E C E^T = D^1/2 (I + Q V diag(lambda) V^T Q^T) D^1/2
        !
        ! with the symmetrically orthonormalized scaled directions
        !
        !     Q = D^-1/2 E dirs_overlap^-1/2,   dirs_overlap = E^T D^-1 E
        !
        ! and the eigenvalues lambda and eigenvectors V of the coupling matrix between
        ! them, dirs_overlap^1/2 C dirs_overlap^1/2; the middle factor has the
        ! eigenvalues 1 + lambda on the span of Q and is the identity elsewhere, and
        ! replacing them by their floored magnitudes as well gives the
        ! positive-definite counterpart, whose inverse is
        !
        !     D^-1 - D^-1 E weights E^T D^-1
        !     weights = basis diag(1 - 1 / |1 + lambda|) basis^T
        !     basis = dirs_overlap^-1/2 V
        !
        ! applied in the eigenbasis of the static part or, for the exponential sum,
        ! which is positive definite itself and takes the place of D^-1, in the
        ! parameter basis; it equals inv_hess_x without a level shift if no eigenvalue
        ! is replaced, and like it needs the response in the preconditioner; for
        ! standard ARH, whose low-rank part is not symmetric, it is the inverse of D
        ! alone
        !
        use opentrustregion_core, only: symm_mat_diag, precond_rel_floor_factor, &
                                        add_error_origin

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: inv_hess_x(:)
        integer(ip), intent(out) :: error

        integer(ip) :: n_param, n_dirs
        real(rp) :: eig_val_thresh
        real(rp), allocatable :: scaled_x(:), dirs_overlap(:, :), eig_vals(:), &
                                 eig_vecs(:, :), inv_sqrt_vals(:), sqrt_overlap(:, :), &
                                 inv_sqrt_overlap(:, :), temp(:, :), &
                                 orth_coupling(:, :), basis(:, :), weights(:, :), &
                                 projected_x(:), weighted_x(:), correction(:)
        external :: dgemm, dgemv

        ! initialize error flag
        error = 0

        ! rebuild the approximate Hessian model if it is stale; every build which needs
        ! the eigendecomposition of the static part for the directions refreshes it,
        ! which only changes together with the model, and the exponential sum is
        ! refreshed here
        call self%rebuild_stale_hess_model(error)
        if (error /= 0) return
        call self%orbitals%refresh_hess_eigen(error)
        if (error /= 0) return

        ! rotate x into the static-Hessian eigenbasis and apply D^-1
        allocate(scaled_x, source=self%orbitals%apply_static_inverse( &
            self%orbitals%rotate_to_hess_eigenbasis(x)))

        ! fall back to the static part alone if there is no low-rank correction or if
        ! it is not symmetric, its projection directions being held apart from the
        ! expansion directions
        if (.not. allocated(self%coupling_matrix) .or. &
            allocated(self%projection_dirs)) then
            inv_hess_x = self%orbitals%rotate_from_hess_eigenbasis(scaled_x)
            return
        end if

        ! get parameters
        n_param = size(x)
        n_dirs = size(self%expansion_dirs, 2)

        ! square root and inverse square root of dirs_overlap = E^T D^-1 E from its
        ! eigendecomposition, both without the eigenvalues at the level of numerical
        ! noise relative to the largest one, which belong to linearly dependent
        ! directions
        allocate(dirs_overlap, source=self%dirs_overlap())
        allocate(eig_vals(n_dirs), eig_vecs(n_dirs, n_dirs))
        call symm_mat_diag(dirs_overlap, eig_vals, eig_vecs, self%settings, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return
        eig_val_thresh = eig_val_noise_factor * maxval(abs(eig_vals)) * epsilon(1.0_rp)
        allocate(inv_sqrt_vals(n_dirs), source=0.0_rp)
        where (eig_vals > eig_val_thresh) inv_sqrt_vals = 1.0_rp / sqrt(eig_vals)
        allocate(sqrt_overlap, &
                 source=spectral_to_dense(eig_vecs, eig_vals * inv_sqrt_vals))
        allocate(inv_sqrt_overlap, source=spectral_to_dense(eig_vecs, inv_sqrt_vals))

        ! eigenvalues lambda and eigenvectors V of the coupling matrix between the
        ! orthonormalized directions, dirs_overlap^1/2 C dirs_overlap^1/2
        allocate(temp(n_dirs, n_dirs), orth_coupling(n_dirs, n_dirs))
        call dgemm("N", "N", n_dirs, n_dirs, n_dirs, 1.0_rp, self%coupling_matrix, &
                   n_dirs, sqrt_overlap, n_dirs, 0.0_rp, temp, n_dirs)
        call dgemm("N", "N", n_dirs, n_dirs, n_dirs, 1.0_rp, sqrt_overlap, n_dirs, &
                   temp, n_dirs, 0.0_rp, orth_coupling, n_dirs)
        call symm_mat_diag(orth_coupling, eig_vals, eig_vecs, self%settings, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! basis = dirs_overlap^-1/2 V and weights = basis diag(1 - 1 / |1 + lambda|)
        ! basis^T with the magnitudes floored
        allocate(basis(n_dirs, n_dirs))
        call dgemm("N", "N", n_dirs, n_dirs, n_dirs, 1.0_rp, inv_sqrt_overlap, n_dirs, &
                   eig_vecs, n_dirs, 0.0_rp, basis, n_dirs)
        allocate(weights, source=spectral_to_dense(basis, 1.0_rp - 1.0_rp / max( &
            abs(1.0_rp + eig_vals), precond_rel_floor_factor)))

        ! correction = D^-1 E weights E^T D^-1 x
        allocate(projected_x(n_dirs), weighted_x(n_dirs), correction(n_param))
        call dgemv("T", n_param, n_dirs, 1.0_rp, self%expansion_dirs, n_param, &
                   scaled_x, 1_ip, 0.0_rp, projected_x, 1_ip)
        call dgemv("N", n_dirs, n_dirs, 1.0_rp, weights, n_dirs, projected_x, 1_ip, &
                   0.0_rp, weighted_x, 1_ip)
        call dgemv("N", n_param, n_dirs, 1.0_rp, self%expansion_dirs, n_param, &
                   weighted_x, 1_ip, 0.0_rp, correction, 1_ip)
        correction = self%orbitals%apply_static_inverse(correction)

        ! result = D^-1 x - correction, rotated back out of the eigenbasis
        inv_hess_x = self%orbitals%rotate_from_hess_eigenbasis(scaled_x - correction)

    end subroutine inv_pd_hess_x_density_qn

    function dirs_overlap_density_qn(self, level_shift) result(overlap)
        !
        ! this function returns the overlap P^T D^-1 E of the projection and the
        ! expansion directions of the low-rank part weighted by the inverse of the
        ! static part, level-shifted or, without a level shift, with its eigenvalues
        ! replaced by their floored magnitudes, in the eigenbasis of the static part,
        ! in which D is diagonal; the projection directions are the expansion
        ! directions where they are not held apart
        !
        use opentrustregion_core, only: level_shifted_divisors
        use otr_common, only: positive_definite_divisors

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), optional :: level_shift
        real(rp), allocatable :: overlap(:, :)

        real(rp), allocatable :: divisors(:)

        ! divisors of either inverse
        allocate(divisors, source=self%orbitals%get_hess_eigval_pairs())
        if (present(level_shift)) then
            divisors = level_shifted_divisors(divisors, level_shift)
        else
            divisors = positive_definite_divisors(divisors, self%orbitals%n_particle)
        end if

        ! overlap of the directions
        if (allocated(self%projection_dirs)) then
            overlap = weighted_dirs_overlap(self%projection_dirs, self%expansion_dirs, &
                                            divisors)
        else
            overlap = weighted_dirs_overlap(self%expansion_dirs, self%expansion_dirs, &
                                            divisors)
        end if

    end function dirs_overlap_density_qn

    function dirs_overlap_density_qn_oao(self, level_shift) result(overlap)
        !
        ! this function returns the overlap P^T D^-1 E of the projection and the
        ! expansion directions of the low-rank part weighted by the inverse of the
        ! static part for the OAO basis, in which the exponential sum gives it as the
        ! combination of the overlaps weighted by its terms, which are only formed once
        ! for every model, since a level shift only changes the weights of the terms;
        ! otherwise it is the overlap in the eigenbasis of the static part
        !
        class(density_qn_oao_type), intent(inout) :: self
        real(rp), intent(in), optional :: level_shift
        real(rp), allocatable :: overlap(:, :)

        integer(ip) :: k
        real(rp), allocatable :: weights(:)

        ! overlap in the eigenbasis of the static part
        if (self%orbitals%settings%static_hess_eigen /= "exponential_sum") then
            overlap = dirs_overlap_density_qn(self, level_shift)
            return
        end if

        ! form the overlaps weighted by every term if the directions have changed, with
        ! the projection directions, which are the expansion directions where they are
        ! not held apart
        if (self%term_overlaps_stale) then
            if (allocated(self%projection_dirs)) then
                call form_term_overlaps(self%projection_dirs)
            else
                call form_term_overlaps(self%expansion_dirs)
            end if
            self%term_overlaps_stale = .false.
        end if

        ! combine them with the weights for the level shift
        allocate(weights, source=self%oao%level_shifted_weights(level_shift))
        overlap = weights(1) * self%term_overlaps(:, :, 1)
        do k = 2, size(weights, kind=ip)
            overlap = overlap + weights(k) * self%term_overlaps(:, :, k)
        end do

    contains

        subroutine form_term_overlaps(projection_dirs)
            !
            ! this subroutine forms the overlaps of the given projection directions
            ! with the expansion directions each term of the exponential sum is applied
            ! to with a weight of one, one direction at a time, so that no transformed
            ! direction is kept
            !
            real(rp), intent(in) :: projection_dirs(:, :)

            integer(ip) :: n_param, n_dirs, n_terms, i, j
            real(rp), allocatable :: unit_weights(:), term_dir(:)
            external :: dgemv

            ! numbers of parameters, directions and terms, that of the constant
            ! included
            n_param = size(projection_dirs, 1, kind=ip)
            n_dirs = size(projection_dirs, 2, kind=ip)
            n_terms = size(self%oao%exponents, kind=ip) + 1

            if (allocated(self%term_overlaps)) deallocate(self%term_overlaps)
            allocate(self%term_overlaps(n_dirs, n_dirs, n_terms), &
                     unit_weights(n_terms), term_dir(n_param))
            do i = 1, n_terms
                unit_weights = 0.0_rp
                unit_weights(i) = 1.0_rp
                do j = 1, n_dirs
                    term_dir = self%oao%exponential_sum_x(self%expansion_dirs(:, j), &
                                                          unit_weights)
                    call dgemv("T", n_param, n_dirs, 1.0_rp, projection_dirs, n_param, &
                               term_dir, 1_ip, 0.0_rp, self%term_overlaps(:, j, i), &
                               1_ip)
                end do
            end do

        end subroutine form_term_overlaps

    end function dirs_overlap_density_qn_oao

    subroutine precond_density_qn(self, residual, mu, precond_residual, error, context)
        !
        ! this subroutine defines the preconditioner of the density QN approximate
        ! Hessian, its level-shifted inverse or, without the response in the
        ! preconditioner, the preconditioner of the static part of the orbitals
        !
        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(in) :: mu
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        if (self%settings%precond_hess /= "static") then
            call self%inv_hess_x(residual, precond_residual, error, mu)
        else
            call self%orbitals%precond(residual, mu, precond_residual, error, context)
        end if

    end subroutine precond_density_qn

    subroutine precond_pd_density_qn(self, residual, precond_residual, error, context)
        !
        ! this subroutine defines the positive-definite preconditioner of the density
        ! QN approximate Hessian, the inverse of its positive-definite counterpart or,
        ! without the response in the preconditioner, the positive-definite
        ! preconditioner of the static part of the orbitals
        !
        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in), target :: residual(:)
        real(rp), intent(out), target :: precond_residual(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        if (self%settings%precond_hess /= "static") then
            call self%inv_pd_hess_x(residual, precond_residual, error)
        else
            call self%orbitals%precond_pd(residual, precond_residual, error, context)
        end if

    end subroutine precond_pd_density_qn

    subroutine get_extra_trial_vectors_density_qn(self, trial_vectors, error, context)
        !
        ! this subroutine returns the extra trial vectors of the orbitals for the
        ! solver's initial trial space
        !
        class(density_qn_type), intent(inout) :: self
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        call self%orbitals%get_extra_trial_vectors(trial_vectors, error, context)

    end subroutine get_extra_trial_vectors_density_qn

    function construct_density_qn_mo(mo) result(density_qn)
        !
        ! this function returns the density QN object for the MO basis pointing to the
        ! given MO object
        !
        use otr_common, only: provided_roles_type

        type(mo_type), intent(in), target :: mo
        type(density_qn_mo_type) :: density_qn

        integer(ip) :: n_ao
        external :: dgemm

        ! point to the orbitals, as an orbital basis and as an MO object, whose
        ! parameters are those of the object, which performs every role but the
        ! projection itself
        density_qn%orbitals => mo
        density_qn%mo => mo
        density_qn%n_param = mo%n_param
        density_qn%provides = provided_roles_type( &
            update_orbs=.true., obj_func=.true., hess_x=.true., precond=.true., &
            precond_pd=.true., get_extra_trial_vectors=.true.)

        ! start with an empty history
        allocate(density_qn%history(0))

        ! keep the current MOs of the first particle channel, which span the MOs of
        ! every channel, as the history basis, together with their product with the AO
        ! overlap matrix, which takes density matrices and orbitals to it
        if (associated(mo%mo_coeff) .and. associated(mo%ao_overlap)) then
            n_ao = size(mo%mo_coeff, 1, kind=ip)
            density_qn%n_hist = size(mo%mo_coeff, 2, kind=ip)
            density_qn%history_coeff = mo%mo_coeff(:, :, 1)
            allocate(density_qn%history_ovlp_coeff, mold=density_qn%history_coeff)
            call dgemm("N", "N", n_ao, density_qn%n_hist, n_ao, 1.0_rp, mo%ao_overlap, &
                       n_ao, density_qn%history_coeff, n_ao, 0.0_rp, &
                       density_qn%history_ovlp_coeff, n_ao)
        end if

    end function construct_density_qn_mo

    function construct_density_qn_oao(oao) result(density_qn)
        !
        ! this function returns the density QN object for the OAO basis pointing to the
        ! given OAO object
        !
        use otr_common, only: provided_roles_type

        type(oao_type), intent(in), target :: oao
        type(density_qn_oao_type) :: density_qn

        ! point to the orbitals, as an orbital basis and as an OAO object, whose
        ! parameters are those of the object, which performs every role but the
        ! projection itself
        density_qn%orbitals => oao
        density_qn%oao => oao
        density_qn%n_param = oao%n_param
        density_qn%n_hist = oao%n_ao
        density_qn%provides = provided_roles_type( &
            update_orbs=.true., obj_func=.true., hess_x=.true., precond=.true., &
            precond_pd=.true., get_extra_trial_vectors=.true.)

        ! start with an empty history
        allocate(density_qn%history(0))

    end function construct_density_qn_oao

    subroutine rotate_trial_density_qn_mo(self, kappa, rot_dm_ao, rot_dm_hist, error)
        !
        ! this subroutine returns the density matrix rotated by kappa in the AO basis
        ! and in the history basis (C_h^T S D S C_h, with C_h the coefficients of the
        ! history basis), the latter from the rotated occupied orbitals, without moving
        ! the current orbitals
        !
        use opentrustregion_core, only: add_error_origin
        use otr_mo, only: rotate_mo_coeff

        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(in) :: kappa(:)
        real(rp), intent(out) :: rot_dm_ao(:, :, :), rot_dm_hist(:, :, :)
        integer(ip), intent(out) :: error

        real(rp), allocatable :: rot_mo_coeff(:, :, :)

        ! rotate MO coefficients and construct the density matrix
        allocate(rot_mo_coeff, mold=self%mo%mo_coeff)
        call rotate_mo_coeff(kappa, self%mo%mo_coeff, self%mo%ao_overlap, &
                             self%mo%mo_channels, rot_mo_coeff, rot_dm_ao, &
                             self%settings, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! density matrix in the history basis from the rotated occupied orbitals
        rot_dm_hist = self%dm_from_orbitals(rot_mo_coeff)

    end subroutine rotate_trial_density_qn_mo

    subroutine rotate_trial_density_qn_oao(self, kappa, rot_dm_ao, rot_dm_hist, error)
        !
        ! this subroutine returns the density matrix rotated by kappa in the AO basis
        ! and in the history basis (the OAO basis) without moving the current orbitals
        !
        use opentrustregion_core, only: add_error_origin
        use otr_oao, only: rotate_dm_ao

        class(density_qn_oao_type), intent(in) :: self
        real(rp), intent(in) :: kappa(:)
        real(rp), intent(out) :: rot_dm_ao(:, :, :), rot_dm_hist(:, :, :)
        integer(ip), intent(out) :: error

        ! rotate density matrix in the AO and OAO basis
        call rotate_dm_ao(kappa, self%oao%dm_oao, self%oao%s_inv_sqrt, rot_dm_ao, &
                          self%settings, error, rot_dm_hist)
        call add_error_origin(error, self%error_origin, self%settings)

    end subroutine rotate_trial_density_qn_oao

    function history_dm_density_qn_mo(self) result(dm)
        !
        ! this function returns the current density matrix in the history basis, C_h^T
        ! S D S C_h with C_h the coefficients of the history basis, which transforms to
        ! the current MO basis like the potentials, from the current occupied orbitals
        !
        class(density_qn_mo_type), intent(in) :: self
        real(rp), allocatable :: dm(:, :, :)

        dm = self%dm_from_orbitals(self%mo%mo_coeff)

    end function history_dm_density_qn_mo

    function history_dm_density_qn_oao(self) result(dm)
        !
        ! this function returns the current density matrix in the history basis (the
        ! OAO basis)
        !
        class(density_qn_oao_type), intent(in) :: self
        real(rp), allocatable :: dm(:, :, :)

        dm = self%oao%dm_oao

    end function history_dm_density_qn_oao

    subroutine to_orbital_basis_density_qn_mo(self, matrix)
        !
        ! this subroutine transforms a matrix given in the AO basis in place to the
        ! basis the orbital object represents its density matrix in, which for the MO
        ! basis is the AO basis itself, so that the matrix is kept
        !
        class(density_qn_mo_type), intent(in) :: self
        real(rp), allocatable, intent(inout) :: matrix(:, :, :)

    end subroutine to_orbital_basis_density_qn_mo

    subroutine to_orbital_basis_density_qn_oao(self, matrix)
        !
        ! this subroutine transforms a matrix given in the AO basis in place to the
        ! basis the orbital object represents its density matrix in, the OAO basis,
        ! which is also the history basis
        !
        use otr_oao, only: symmetric_transformation

        class(density_qn_oao_type), intent(in) :: self
        real(rp), allocatable, intent(inout) :: matrix(:, :, :)

        call symmetric_transformation(self%oao%s_inv_sqrt, matrix)

    end subroutine to_orbital_basis_density_qn_oao

    subroutine to_history_basis_density_qn_mo(self, matrix)
        !
        ! this subroutine transforms a potential given in the AO basis to the history
        ! basis, C_h^T V C_h with C_h the coefficients of the history basis, replacing
        ! the potential, whose dimension changes
        !
        use otr_mo, only: mo_transform

        class(density_qn_mo_type), intent(in) :: self
        real(rp), allocatable, intent(inout) :: matrix(:, :, :)

        real(rp), allocatable :: matrix_hist(:, :, :)
        integer(ip) :: i

        allocate(matrix_hist(self%n_hist, self%n_hist, size(matrix, 3)))
        do i = 1, size(matrix, 3, kind=ip)
            matrix_hist(:, :, i) = mo_transform(self%history_coeff, matrix(:, :, i))
        end do
        call move_alloc(matrix_hist, matrix)

    end subroutine to_history_basis_density_qn_mo

    subroutine ov_partition_density_qn_mo(self, partition, error)
        !
        ! this subroutine returns the partition of the current point into occupied and
        ! virtual space in the history basis (for the MO basis the current MOs of every
        ! particle channel in it, C_h^T S C with C_h the coefficients of the history
        ! basis), the occupied and the virtual MOs rotated by the eigenvectors of their
        ! Fock matrix blocks, which it refreshes, so that the differences are packed
        ! into the parameters of the eigenbasis of the static part, unless the
        ! directions are formed in the parameter basis, and returns an error if the MOs
        ! do not span the space of the history basis, as they do as long as only the
        ! orbital updates rotate them
        !
        use opentrustregion_core, only: verbosity_error

        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(out), allocatable :: partition(:, :, :)
        integer(ip), intent(out) :: error

        integer(ip) :: n_ao, n_occ, n_virt, i, j
        character(len=300) :: msg
        real(rp), allocatable :: block(:, :)
        real(rp), external :: dnrm2
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs
        n_ao = size(self%mo%mo_coeff, 1, kind=ip)

        ! transform the MOs of every particle channel to the history basis
        allocate(partition(self%n_hist, self%n_hist, self%orbitals%n_particle))
        do i = 1, self%orbitals%n_particle
            call dgemm("T", "N", self%n_hist, self%n_hist, n_ao, 1.0_rp, &
                       self%history_ovlp_coeff, n_ao, self%mo%mo_coeff(:, :, i), n_ao, &
                       0.0_rp, partition(:, :, i), self%n_hist)

            ! an orthonormal MO keeps its full norm in the history basis only if it
            ! lies in it, which every column of the partition has to show to within
            ! the threshold
            do j = 1, self%n_hist
                if (.not. abs(dnrm2(self%n_hist, partition(:, j, i), 1_ip)**2 - &
                              1.0_rp) <= history_span_thresh) then
                    write(msg, '(A, I0, A)') "The MOs of particle channel ", i, &
                        " do not span the same space as those the density QN "// &
                        "object was constructed with."
                    call self%settings%log(msg, verbosity_error, .true.)
                    error = 1
                    return
                end if
            end do
        end do

        ! rotate the occupied and the virtual MOs of every particle channel by the
        ! eigenvectors of the occupied-occupied and virtual-virtual Fock matrix blocks,
        ! refreshed if they have changed, except for the diagonal approximation, whose
        ! eigenbasis is the MO basis, and without the response in the preconditioner,
        ! with which the directions are formed in the parameter basis
        if (self%orbitals%settings%static_hess_eigen == "diagonal" .or. &
            self%settings%precond_hess == "static") return
        call self%orbitals%refresh_hess_eigen(error)
        if (error /= 0) return
        do i = 1, self%orbitals%n_particle
            n_occ = self%mo%mo_channels(i)%n_occ
            n_virt = self%n_hist - n_occ
            if (n_occ > 0) then
                block = partition(:, :n_occ, i)
                call dgemm("N", "N", self%n_hist, n_occ, n_occ, 1.0_rp, block, &
                           self%n_hist, self%mo%mo_channels(i)%occ_eigvecs, n_occ, &
                           0.0_rp, partition(:, :n_occ, i), self%n_hist)
            end if
            if (n_virt > 0) then
                block = partition(:, n_occ + 1:, i)
                call dgemm("N", "N", self%n_hist, n_virt, n_virt, 1.0_rp, block, &
                           self%n_hist, self%mo%mo_channels(i)%virt_eigvecs, n_virt, &
                           0.0_rp, partition(:, n_occ + 1:, i), self%n_hist)
            end if
        end do

    end subroutine ov_partition_density_qn_mo

    subroutine ov_partition_density_qn_oao(self, partition, error)
        !
        ! this subroutine returns the partition of the current point into occupied and
        ! virtual space in the history basis (for the OAO basis the density matrix, the
        ! projector onto the occupied space), multiplied from the right by the
        ! eigenvectors of the static part of the Hessian, which it refreshes, so that
        ! the differences are packed into the parameters of its eigenbasis; where the
        ! directions are formed in the parameter basis, the partition is the density
        ! matrix the object holds, and none is returned
        !
        class(density_qn_oao_type), intent(in) :: self
        real(rp), intent(out), allocatable :: partition(:, :, :)
        integer(ip), intent(out) :: error

        integer(ip) :: n_ao, i
        external :: dgemm

        ! initialize error flag
        error = 0

        ! none for the diagonal approximation, whose eigenbasis is the OAO basis, for
        ! the exponential sum, which is applied in it, and without the response in the
        ! preconditioner, with which the directions are formed in the parameter basis,
        ! since the partition is then the density matrix the object holds
        if (self%orbitals%settings%static_hess_eigen == "diagonal" .or. &
            self%orbitals%settings%static_hess_eigen == "exponential_sum" .or. &
            self%settings%precond_hess == "static") return

        ! otherwise D W with the eigenvectors W, refreshed if they have changed
        call self%orbitals%refresh_hess_eigen(error)
        if (error /= 0) return
        n_ao = self%n_hist
        allocate(partition, mold=self%oao%dm_oao)
        do i = 1, self%orbitals%n_particle
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%oao%dm_oao(:, :, i), &
                       n_ao, self%oao%hess_eigvecs(:, :, i), n_ao, 0.0_rp, &
                       partition(:, :, i), n_ao)
        end do

    end subroutine ov_partition_density_qn_oao

    subroutine pack_differences_density_qn_mo(self, cols, partition, packed, sources)
        !
        ! this subroutine expresses history columns, the triangles of the difference
        ! matrices in the history basis of every particle channel, as packed columns,
        ! their parameters, for the MO basis the same-irrep entries of their
        ! occupied-virtual blocks between the current MOs in the history basis (the
        ! partition), which take two products with the occupied MOs, rather than a
        ! transformation of every difference matrix as a whole; every particle channel
        ! is packed from the matrices of the given source channel or else from its own
        !
        use otr_mo, only: pack_ov

        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(in) :: cols(:, :)
        real(rp), intent(in), allocatable :: partition(:, :, :)
        real(rp), intent(out), allocatable :: packed(:, :)
        integer(ip), intent(in), optional :: sources(:)

        integer(ip) :: n_hist, n_occ, n_virt, i, k, source
        integer(ip), allocatable :: history_rows(:, :), packed_rows(:, :)
        real(rp), allocatable :: diff(:, :), diff_occ(:, :), ov_block(:, :)
        external :: dsymm, dgemm

        ! dimension of the history basis
        n_hist = self%n_hist

        ! pack the occupied-virtual block between the MOs of every particle channel of
        ! every difference matrix, whose upper triangle is filled from the triangle of
        ! the source channel in the column, as the symmetric product with the occupied
        ! MOs reads it; a channel without occupied orbitals has an empty block, for
        ! which BLAS still needs a leading dimension of at least one
        allocate(history_rows, source=self%history_channel_rows())
        allocate(packed_rows, source=self%packed_channel_rows())
        allocate(packed(self%orbitals%n_param, size(cols, 2)), diff(n_hist, n_hist))
        do i = 1, self%orbitals%n_particle
            source = i
            if (present(sources)) source = sources(i)
            n_occ = self%mo%mo_channels(i)%n_occ
            n_virt = n_hist - n_occ
            allocate(diff_occ(n_hist, n_occ), ov_block(n_occ, n_virt))
            do k = 1, size(cols, 2, kind=ip)
                call triangle_to_upper( &
                    cols(history_rows(1, source):history_rows(2, source), k), diff)
                call dsymm("L", "U", n_hist, n_occ, 1.0_rp, diff, n_hist, &
                           partition(:, :, i), n_hist, 0.0_rp, diff_occ, n_hist)
                call dgemm("T", "N", n_occ, n_virt, n_hist, 1.0_rp, diff_occ, n_hist, &
                           partition(:, n_occ + 1:, i), n_hist, 0.0_rp, ov_block, &
                           max(1_ip, n_occ))
                packed(packed_rows(1, i):packed_rows(2, i), k) = &
                    pack_ov(ov_block, self%mo%mo_channels(i))
            end do
            deallocate(diff_occ, ov_block)
        end do

    end subroutine pack_differences_density_qn_mo

    subroutine pack_differences_density_qn_oao(self, cols, partition, packed, sources)
        !
        ! this subroutine packs history columns, the triangles of the difference
        ! matrices M in the history basis, into parameters, for the OAO basis the
        ! occupied-virtual projections D M (I - D) - (I - D) M D with the current
        ! density matrix D, rotated into the eigenbasis of the static part of the
        ! Hessian by its eigenvectors W as W^T (...) W; since M and D are symmetric,
        ! these equal (W^T M D W)^T - W^T M D W, so that the products of M with the
        ! partition D W and of W^T with the result per matrix suffice; without a
        ! partition, where the directions are formed in the parameter basis, the
        ! product of M with the density matrix the object holds suffices; every
        ! particle channel is packed from the matrices of the given source channel or
        ! else from its own
        !
        use otr_oao, only: pack_add_transpose

        class(density_qn_oao_type), intent(in) :: self
        real(rp), intent(in) :: cols(:, :)
        real(rp), intent(in), allocatable :: partition(:, :, :)
        real(rp), intent(out), allocatable :: packed(:, :)
        integer(ip), intent(in), optional :: sources(:)

        integer(ip) :: n_ao, i, k, source
        integer(ip), allocatable :: history_rows(:, :)
        real(rp), allocatable :: diff(:, :), diff_partition(:, :), diff_dm(:, :, :)
        external :: dsymm, dgemm

        ! number of AOs
        n_ao = self%n_hist

        ! form the product W^T M D W of every difference matrix, whose upper triangle
        ! is filled from the triangle of the source channel in its column, and pack the
        ! commutator (W^T M D W)^T - W^T M D W
        allocate(history_rows, source=self%history_channel_rows())
        allocate(packed(self%orbitals%n_param, size(cols, 2)), diff(n_ao, n_ao), &
                 diff_dm(n_ao, n_ao, self%orbitals%n_particle))
        if (allocated(partition)) allocate(diff_partition(n_ao, n_ao))
        do k = 1, size(cols, 2, kind=ip)
            do i = 1, self%orbitals%n_particle
                source = i
                if (present(sources)) source = sources(i)
                call triangle_to_upper( &
                    cols(history_rows(1, source):history_rows(2, source), k), diff)
                if (allocated(partition)) then
                    call dsymm("L", "U", n_ao, n_ao, 1.0_rp, diff, n_ao, &
                               partition(:, :, i), n_ao, 0.0_rp, diff_partition, n_ao)
                    call dgemm("T", "N", n_ao, n_ao, n_ao, 1.0_rp, &
                               self%oao%hess_eigvecs(:, :, i), n_ao, diff_partition, &
                               n_ao, 0.0_rp, diff_dm(:, :, i), n_ao)
                else
                    call dsymm("L", "U", n_ao, n_ao, 1.0_rp, diff, n_ao, &
                               self%oao%dm_oao(:, :, i), n_ao, 0.0_rp, &
                               diff_dm(:, :, i), n_ao)
                end if
            end do
            packed(:, k) = &
                pack_add_transpose(diff_dm, -1.0_rp, 1.0_rp, self%orbitals%n_param)
        end do

    end subroutine pack_differences_density_qn_oao

    function pack_adjoint_density_qn_mo(self, x) result(adjoint)
        !
        ! this function returns the adjoint of the packing of history columns with the
        ! partition the object keeps applied to a parameter vector, the triangles of
        ! the symmetric matrices of every particle channel whose inner products with
        ! the difference matrices of a history column are the dot products of its
        ! packed column with the vector, for the MO basis the symmetrized product
        ! P_o X P_v^T of the occupied-virtual block X of the vector, which vanishes
        ! between orbitals of different irreps, with the occupied and the virtual MOs
        ! P_o and P_v in the history basis (the partition), which take two products
        ! with an inner or outer dimension of the number of occupied orbitals, the
        ! second a symmetric rank-2k update of the upper triangle
        !
        use otr_mo, only: unpack_ov

        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(in) :: x(:)
        real(rp), allocatable :: adjoint(:, :)

        integer(ip) :: n_hist, n_occ, n_virt, i
        integer(ip), allocatable :: packed_rows(:, :)
        real(rp), allocatable :: ov_block(:, :), virt_block(:, :), matrix(:, :, :)
        external :: dgemm, dsyr2k

        ! dimension of the history basis
        n_hist = self%n_hist

        ! form P_v X^T and the upper triangle of (P_o X P_v^T + P_v X^T P_o^T) / 2 for
        ! every particle channel; a channel without occupied orbitals has an empty
        ! block, for which BLAS still needs a leading dimension of at least one
        allocate(packed_rows, source=self%packed_channel_rows())
        allocate(matrix(n_hist, n_hist, self%orbitals%n_particle))
        do i = 1, self%orbitals%n_particle
            n_occ = self%mo%mo_channels(i)%n_occ
            n_virt = n_hist - n_occ
            ov_block = unpack_ov(x(packed_rows(1, i):packed_rows(2, i)), &
                                 self%mo%mo_channels(i))
            allocate(virt_block(n_hist, n_occ))
            call dgemm("N", "T", n_hist, n_occ, n_virt, 1.0_rp, &
                       self%partition(:, n_occ + 1:, i), n_hist, ov_block, &
                       max(1_ip, n_occ), 0.0_rp, virt_block, n_hist)
            call dsyr2k("U", "N", n_hist, n_occ, 0.5_rp, self%partition(:, :, i), &
                        n_hist, virt_block, n_hist, 0.0_rp, matrix(:, :, i), n_hist)
            deallocate(virt_block)
        end do
        adjoint = upper_to_triangle(matrix)

    end function pack_adjoint_density_qn_mo

    function pack_adjoint_density_qn_oao(self, x) result(adjoint)
        !
        ! this function returns the adjoint of the packing of history columns with the
        ! partition the object keeps applied to a parameter vector, the triangles of
        ! the symmetric matrices of every particle channel whose inner products with
        ! the difference matrices of a history column are the dot products of its
        ! packed column with the vector, for the OAO basis, which keeps none, with the
        ! density matrix D the object holds, (D X - X D) / 2 with the antisymmetric
        ! matrix X of the vector; since D is symmetric, this equals
        ! (D X + (D X)^T) / 2, so that a single product per matrix suffices
        !
        use otr_oao, only: unpack_asymm, add_transpose

        class(density_qn_oao_type), intent(in) :: self
        real(rp), intent(in) :: x(:)
        real(rp), allocatable :: adjoint(:, :)

        integer(ip) :: n_ao, i
        real(rp), allocatable :: x_full(:, :, :), matrix(:, :, :)
        external :: dsymm

        ! number of AOs
        n_ao = self%n_hist

        ! form D X and add its transpose for every particle channel
        allocate(x_full, source=unpack_asymm(x, self%orbitals%n_particle, n_ao))
        allocate(matrix, mold=x_full)
        do i = 1, self%orbitals%n_particle
            call dsymm("L", "U", n_ao, n_ao, 1.0_rp, self%oao%dm_oao(:, :, i), n_ao, &
                       x_full(:, :, i), n_ao, 0.0_rp, matrix(:, :, i), n_ao)
            call add_transpose(matrix(:, :, i), 0.5_rp, 0.5_rp)
        end do
        deallocate(x_full)
        adjoint = upper_to_triangle(matrix)

    end function pack_adjoint_density_qn_oao

    function packed_channel_rows_density_qn_mo(self) result(rows)
        !
        ! this function returns the rows every particle channel occupies in a packed
        ! column, which holds the occupied-virtual rotations of every channel in the MO
        ! basis between orbitals of the same irrep
        !
        use otr_mo, only: mo_param_rows

        class(density_qn_mo_type), intent(in) :: self
        integer(ip), allocatable :: rows(:, :)

        rows = mo_param_rows(self%mo%mo_channels)

    end function packed_channel_rows_density_qn_mo

    function packed_channel_rows_density_qn_oao(self) result(rows)
        !
        ! this function returns the rows every particle channel occupies in a packed
        ! column, which holds the antisymmetric parameters of every channel in the OAO
        ! basis
        !
        use otr_common, only: channel_rows

        class(density_qn_oao_type), intent(in) :: self
        integer(ip), allocatable :: rows(:, :)

        integer(ip) :: n_ao, n_particle

        ! number of AOs and number of particles
        n_ao = self%orbitals%n_ao
        n_particle = self%orbitals%n_particle

        ! every particle channel holds the same number of rows
        rows = channel_rows(spread(n_ao * (n_ao - 1) / 2, 1, n_particle))

    end function packed_channel_rows_density_qn_oao

    function hess_x_static_density_qn_mo(self, x) result(hess_x)
        !
        ! this function applies the static part of the Hessian in the MO basis (which
        ! is built from the occupied-occupied and virtual-virtual blocks of the Fock
        ! matrix) to a trial vector
        !
        use otr_mo, only: hess_x_static_mo

        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(in) :: x(:)
        real(rp), allocatable :: hess_x(:)

        hess_x = hess_x_static_mo(x, self%mo%mo_channels)

    end function hess_x_static_density_qn_mo

    function hess_x_static_density_qn_oao(self, x) result(hess_x)
        !
        ! this function applies the static part of the Hessian in the OAO basis (which
        ! is built from the virtual-virtual minus the occupied-occupied part of the
        ! Fock matrix) to a trial vector
        !
        use otr_common, only: orbital_energy_scale
        use otr_oao, only: unpack_asymm, hess_x_static_oao, project_ov, &
                           pack_add_transpose

        class(density_qn_oao_type), intent(in) :: self
        real(rp), intent(in) :: x(:)
        real(rp), allocatable :: hess_x(:)

        integer(ip) :: n_ao, n_particle
        real(rp) :: scale
        real(rp), allocatable :: x_full(:, :, :), hess_x_full(:, :, :)

        ! number of AOs and number of particles
        n_ao = self%orbitals%n_ao
        n_particle = self%orbitals%n_particle

        ! unpack trial vector
        allocate(x_full, source=unpack_asymm(x, n_particle, n_ao))

        ! get static part
        allocate(hess_x_full, source=hess_x_static_oao(x_full, self%oao%fock_static))

        ! project, scale and pack the static part; the static part is already confined
        ! to the occupied-virtual and virtual-occupied subspace in exact arithmetic,
        ! but projecting prevents numerical leakage into the redundant subspace
        scale = orbital_energy_scale(n_particle)
        hess_x = pack_add_transpose(project_ov(hess_x_full, self%oao%dm_oao), scale, &
                                    -scale, size(x, kind=ip))

    end function hess_x_static_density_qn_oao

    function dm_from_orbitals_density_qn_mo(self, coeff) result(dm)
        !
        ! this function returns the density matrix of the occupied ones of the given
        ! MOs of every particle channel in the history basis, C_h^T S C_o C_o^T S C_h
        ! with C_h the coefficients of the history basis, as W W^T with W = (S C_h)^T
        ! C_o, which takes products with the occupied MOs only rather than the two
        ! products of transforming the density matrix
        !
        class(density_qn_mo_type), intent(in) :: self
        real(rp), intent(in) :: coeff(:, :, :)
        real(rp), allocatable :: dm(:, :, :)

        integer(ip) :: n_ao, n_occ, i
        real(rp), allocatable :: occ_hist(:, :)
        external :: dgemm

        ! number of AOs
        n_ao = size(coeff, 1, kind=ip)

        ! occupied MOs of every particle channel in the history basis and their
        ! product with themselves
        allocate(dm(self%n_hist, self%n_hist, self%orbitals%n_particle))
        do i = 1, self%orbitals%n_particle
            n_occ = self%mo%mo_channels(i)%n_occ
            allocate(occ_hist(self%n_hist, n_occ))
            call dgemm("T", "N", self%n_hist, n_occ, n_ao, 1.0_rp, &
                       self%history_ovlp_coeff, n_ao, coeff(:, :, i), n_ao, 0.0_rp, &
                       occ_hist, self%n_hist)
            call dgemm("N", "T", self%n_hist, self%n_hist, n_occ, 1.0_rp, occ_hist, &
                       self%n_hist, occ_hist, self%n_hist, 0.0_rp, dm(:, :, i), &
                       self%n_hist)
            deallocate(occ_hist)
        end do

    end function dm_from_orbitals_density_qn_mo

    function channel_split_columns(packed, rows) result(raw)
        !
        ! this function returns the open-shell packed columns one spin channel at a
        ! time: column i holds channel 1 of packed column i, column n_list+i holds
        ! channel 2; the two are never summed, since the per-channel metric contraction
        ! does not mix channels
        !
        real(rp), intent(in) :: packed(:, :)
        integer(ip), intent(in) :: rows(:, :)
        real(rp), allocatable :: raw(:, :)

        integer(ip) :: n_list

        ! place every channel in its own set of columns, zeroing the other channel
        n_list = size(packed, 2, kind=ip)
        allocate(raw(size(packed, 1), 2 * n_list))
        raw = 0.0_rp
        raw(rows(1, 1):rows(2, 1), :n_list) = packed(rows(1, 1):rows(2, 1), :)
        raw(rows(1, 2):rows(2, 2), n_list + 1:) = packed(rows(1, 2):rows(2, 2), :)

    end function channel_split_columns

    function channel_combined_columns(same, opp, rows) result(raw)
        !
        ! this function returns the open-shell packed columns two channels at a time:
        ! column i combines channel 1 of the same-spin potential with channel 2 of the
        ! opposite-spin potential, column n_list+i the mirror image
        !
        real(rp), intent(in) :: same(:, :), opp(:, :)
        integer(ip), intent(in) :: rows(:, :)
        real(rp), allocatable :: raw(:, :)

        integer(ip) :: n_list

        ! combine the channels of the same-spin and opposite-spin potentials
        n_list = size(same, 2, kind=ip)
        allocate(raw(size(same, 1), 2 * n_list))
        raw(rows(1, 1):rows(2, 1), :n_list) = same(rows(1, 1):rows(2, 1), :)
        raw(rows(1, 2):rows(2, 2), :n_list) = opp(rows(1, 2):rows(2, 2), :)
        raw(rows(1, 1):rows(2, 1), n_list + 1:) = opp(rows(1, 1):rows(2, 1), :)
        raw(rows(1, 2):rows(2, 2), n_list + 1:) = same(rows(1, 2):rows(2, 2), :)

    end function channel_combined_columns

    subroutine discard_low_rank_hess_factors(self)
        !
        ! this subroutine discards the factors of the low-rank part of the approximate
        ! Hessian and the partition the Hessian linear transformation forms its
        ! directions with, and marks the overlaps of the directions stale
        !
        class(density_qn_type), intent(inout) :: self

        self%term_overlaps_stale = .true.
        if (allocated(self%expansion_dirs)) deallocate(self%expansion_dirs)
        if (allocated(self%projection_dirs)) deallocate(self%projection_dirs)
        if (allocated(self%coupling_matrix)) deallocate(self%coupling_matrix)
        if (allocated(self%partition)) deallocate(self%partition)

    end subroutine discard_low_rank_hess_factors

    subroutine low_rank_columns(self, quantity, cols, partition, columns, sources)
        !
        ! this subroutine returns the columns the directions of the low-rank part of
        ! the approximate Hessian are rebased from for the history columns of a
        ! quantity, every particle channel from the given source channel of the history
        ! columns or else from its own: their packed columns or, without the response
        ! in the preconditioner, their coefficients over the differences of the
        ! quantities of the history entries from the current point, one for the
        ! quantity itself and, for the linear potential, one for the Coulomb and minus
        ! one for the exact-exchange potential, which the Hessian linear transformation
        ! combines from the history, so that no history column is packed; the
        ! coefficients of a column are ordered by history entry, source channel,
        ! quantity and particle channel, the first running fastest
        !
        class(density_qn_type), intent(in) :: self
        integer(ip), intent(in) :: quantity
        real(rp), intent(in) :: cols(:, :)
        real(rp), intent(in), allocatable :: partition(:, :, :)
        real(rp), intent(out), allocatable, target :: columns(:, :)
        integer(ip), intent(in), optional :: sources(:)

        integer(ip) :: n_particle, n_list, k, i, source
        real(rp), pointer, contiguous :: coeffs(:, :, :, :)

        ! packed columns with the response in the preconditioner
        if (self%settings%precond_hess /= "static") then
            call self%pack_differences(cols, partition, columns, sources)
            return
        end if

        ! number of particle channels and history entries
        n_particle = self%orbitals%n_particle
        n_list = size(self%history, kind=ip)

        ! set the coefficients of every column through a view of the column ordered by
        ! history entry, source channel, quantity and particle channel
        allocate(columns(n_list * n_particle * n_quantities * n_particle, n_list))
        columns = 0.0_rp
        do k = 1, n_list
            coeffs(1:n_list, 1:n_particle, 1:n_quantities, 1:n_particle) => &
                columns(:, k)
            do i = 1, n_particle
                source = i
                if (present(sources)) source = sources(i)
                if (quantity == linear_quantity) then
                    coeffs(k, source, coulomb_quantity, i) = 1.0_rp
                    coeffs(k, source, exchange_quantity, i) = -1.0_rp
                else
                    coeffs(k, source, quantity, i) = 1.0_rp
                end if
            end do
        end do

    end subroutine low_rank_columns

    subroutine store_low_rank_dirs(self, block, raw, map, chol, offset)
        !
        ! this subroutine stores a block of the directions of the low-rank part of the
        ! approximate Hessian, packed columns or their coefficients (low_rank_columns)
        ! rebased into the orthonormalized basis given by map and chol, with as many
        ! rows as these, in the columns the QN method gives the block among the
        ! expansion or projection directions, from the given offset within the block
        ! on; the directions are allocated with the first block stored into them, for
        ! the numbers of linear and non-linear directions of the object, and a block
        ! the QN method does not use is not stored:
        ! - multisecant SR1 expands in and contracts against the linear and the
        !   non-linear potential difference directions
        ! - subspace-projected multisecant expands in and contracts against the linear
        !   and the non-linear density matrix difference directions
        ! - symmetrized ARH and multisecant PSB expand in and contract against the
        !   density matrix and the potential difference directions of the linear and
        !   then of the non-linear system
        ! - standard ARH expands in the potential and contracts against the density
        !   matrix difference directions of both systems, the only method whose
        !   projection directions are held apart
        !
        class(density_qn_type), intent(inout) :: self
        integer(ip), intent(in) :: block, map(:)
        real(rp), intent(in) :: raw(:, :), chol(:, :)
        integer(ip), intent(in), optional :: offset

        integer(ip) :: n_linear, n_nonlinear, n_dirs, first
        logical :: projection

        ! nothing to store for an empty block
        if (size(map) == 0) return

        ! numbers of linear and non-linear directions
        n_linear = self%n_linear_dirs
        n_nonlinear = self%n_nonlinear_dirs

        ! number of expansion directions of the QN method and the column before the
        ! block, whose directions are projection directions only for standard ARH
        projection = .false.
        select case (self%settings%qn_method)
        case ("ms_sr1")
            n_dirs = n_linear + n_nonlinear
            select case (block)
            case (linear_potential_dirs_block)
                first = 0
            case (nonlinear_potential_dirs_block)
                first = n_linear
            case default
                return
            end select
        case ("ms_sp")
            n_dirs = n_linear + n_nonlinear
            select case (block)
            case (dm_dirs_block)
                first = 0
            case (dm_nonlinear_dirs_block)
                first = n_linear
            case default
                return
            end select
        case ("sym_arh", "ms_psb")
            n_dirs = 2 * (n_linear + n_nonlinear)
            select case (block)
            case (dm_dirs_block)
                first = 0
            case (linear_potential_dirs_block)
                first = n_linear
            case (dm_nonlinear_dirs_block)
                first = 2 * n_linear
            case (nonlinear_potential_dirs_block)
                first = 2 * n_linear + n_nonlinear
            end select
        case ("arh")
            n_dirs = n_linear + n_nonlinear
            projection = block == dm_dirs_block .or. block == dm_nonlinear_dirs_block
            select case (block)
            case (linear_potential_dirs_block, dm_dirs_block)
                first = 0
            case (nonlinear_potential_dirs_block, dm_nonlinear_dirs_block)
                first = n_linear
            end select
        end select
        if (present(offset)) first = first + offset

        ! allocate the directions with the first block stored into them
        if (.not. allocated(self%expansion_dirs)) then
            allocate(self%expansion_dirs(size(raw, 1), n_dirs))
            if (self%settings%qn_method == "arh") &
                allocate(self%projection_dirs(size(raw, 1), n_dirs))
        end if

        ! rebase the packed columns into the columns of the block
        if (projection) then
            call rebase_dirs(raw, map, chol, &
                             self%projection_dirs(:, first + 1:first + size(map)))
        else
            call rebase_dirs(raw, map, chol, &
                             self%expansion_dirs(:, first + 1:first + size(map)))
        end if

    end subroutine store_low_rank_dirs

    subroutine get_low_rank_hess_factors(self)
        !
        ! this subroutine assembles the low-rank part of the approximate Hessian in the
        ! packed parameter space, as
        !
        !     G_low_rank = expansion_dirs * coupling_matrix * transpose(projection_dirs)
        !
        ! by constructing coupling_matrix for the expansion_dirs and projection_dirs
        ! the model builders stored (store_low_rank_dirs), the latter held apart only
        ! where they differ from the expansion directions, for standard ARH, and the
        ! expansion directions otherwise
        !
        ! the response is defined through Frobenius inner products
        ! <history_k, delta_dm(x)> of a history matrix with the density response to the
        ! parameter vector x, yet the whole correction can be expressed on packed
        ! parameter vectors alone, since in both orbital bases this contraction is
        ! twice the plain dot product <dirs(:, k), x> of the packed history column with
        ! x:
        ! - in the OAO basis, the density response is project_symm of the unpacked x
        !   and the packed column holds the antisymmetric projection
        !   D M (I - D) - (I - D) M D of the history matrix M, and the two projections
        !   (on antisymmetric and on symmetric input, respectively) are adjoint with
        !   respect to the Frobenius inner product
        ! - in the MO basis, the density response has x as both of its off-diagonal
        !   blocks, which vanish between orbitals of different irreps, and the packed
        !   column holds the occupied-virtual block of the symmetric history matrix
        !   between orbitals of the same irrep, so both off-diagonal blocks contribute
        !   the same dot product
        ! packing and projecting are linear, so the output expansion of the response
        ! collapses the same way
        !
        ! every closed-shell coupling matrix therefore carries an overall factor of 8:
        ! the factor of 2 above, times a factor of 4 (or 2) for the closed- (or
        ! open-)shell scaling of the Hessian linear transformation
        !
        class(density_qn_type), intent(inout) :: self

        integer(ip) :: n_linear, n_nonlinear, n_total, i
        real(rp) :: shell_scale

        ! set scaling factor for closed- and open-shell systems
        shell_scale = merge(1.0_rp, 0.5_rp, self%orbitals%n_particle == 1)

        ! numbers of linear and non-linear directions
        n_linear = self%n_linear_dirs
        n_nonlinear = self%n_nonlinear_dirs

        select case (self%settings%qn_method)
        ! multisecant SR1: the linear and non-linear parts of the potential enter as
        ! independent blocks, each contracted against its own inverse rather than
        ! against a single inverse of the summed potential
        case ("ms_sr1")
            n_total = n_linear + n_nonlinear
            if (n_total == 0) return

            allocate(self%coupling_matrix(n_total, n_total))
            self%coupling_matrix = 0.0_rp
            self%coupling_matrix(:n_linear, :n_linear) = 8.0_rp * shell_scale * &
                                                         self%a_inv
            self%coupling_matrix(n_linear + 1:, n_linear + 1:) = &
                8.0_rp * shell_scale * self%a_inv_comb

        ! subspace-projected multisecant: the response both expands in and contracts
        ! against the density difference history alone
        case ("ms_sp")
            n_total = n_linear + n_nonlinear
            if (n_total == 0) return

            allocate(self%coupling_matrix(n_total, n_total))
            self%coupling_matrix = 0.0_rp
            self%coupling_matrix(:n_linear, :n_linear) = 8.0_rp * shell_scale * &
                                                         self%a_sym
            self%coupling_matrix(n_linear + 1:, n_linear + 1:) = &
                8.0_rp * shell_scale * self%a_sym_nonlinear

        ! symmetrized ARH: the density and potential difference histories couple in
        ! both directions, so the coupling matrix is purely off-diagonal; also
        ! introduces an additional factor of 1/2
        case ("sym_arh")
            n_total = 2 * (n_linear + n_nonlinear)
            if (n_total == 0) return

            allocate(self%coupling_matrix(n_total, n_total))
            ! the metric scaling collapses in the orthonormalized S-basis
            self%coupling_matrix = 0.0_rp
            do i = 1, n_linear
                self%coupling_matrix(i, n_linear + i) = 4.0_rp * shell_scale
                self%coupling_matrix(n_linear + i, i) = 4.0_rp * shell_scale
            end do
            do i = 1, n_nonlinear
                self%coupling_matrix(2 * n_linear + i, 2 * n_linear + n_nonlinear + &
                                     i) = 4.0_rp * shell_scale
                self%coupling_matrix(2 * n_linear + n_nonlinear + i, &
                                     2 * n_linear + i) = 4.0_rp * shell_scale
            end do

        ! multisecant PSB: the symmetrized ARH coupling with an additional
        ! density-density block subtracting the doubly counted curvature
        case ("ms_psb")
            n_total = 2 * (n_linear + n_nonlinear)
            if (n_total == 0) return

            allocate(self%coupling_matrix(n_total, n_total))
            self%coupling_matrix = 0.0_rp
            self%coupling_matrix(:n_linear, :n_linear) = -8.0_rp * shell_scale * &
                                                         self%a_sym
            self%coupling_matrix(2 * n_linear + 1:2 * n_linear + n_nonlinear, &
                                 2 * n_linear + 1:2 * n_linear + n_nonlinear) = &
                -8.0_rp * shell_scale * self%a_sym_nonlinear
            ! the metric scaling in the off-diagonal blocks collapses in the
            ! orthonormalized S-basis
            do i = 1, n_linear
                self%coupling_matrix(i, n_linear + i) = 8.0_rp * shell_scale
                self%coupling_matrix(n_linear + i, i) = 8.0_rp * shell_scale
            end do
            do i = 1, n_nonlinear
                self%coupling_matrix(2 * n_linear + i, 2 * n_linear + n_nonlinear + &
                                     i) = 8.0_rp * shell_scale
                self%coupling_matrix(2 * n_linear + n_nonlinear + i, &
                                     2 * n_linear + i) = 8.0_rp * shell_scale
            end do

        ! standard ARH: the response expands in the potential difference history while
        ! contracting against the density difference history, so unlike every other
        ! method the two sets of directions differ
        case ("arh")
            n_total = n_linear + n_nonlinear
            if (n_total == 0) return

            allocate(self%coupling_matrix(n_total, n_total))
            self%coupling_matrix = 0.0_rp
            ! the metric scaling collapses in the orthonormalized S-basis
            do i = 1, n_total
                self%coupling_matrix(i, i) = 8.0_rp * shell_scale
            end do
        end select

    end subroutine get_low_rank_hess_factors

    subroutine build_a_part(dm_cols, v_cols, a)
        !
        ! this subroutine constructs A = S^T Y for a single part of a coupled
        ! potential-difference response from its history columns and symmetrizes it
        !
        real(rp), intent(in) :: dm_cols(:, :), v_cols(:, :)
        real(rp), intent(out) :: a(:, :)

        integer(ip) :: n_dm, flat_len
        external :: dgemm

        ! nothing to build for an empty history
        n_dm = size(dm_cols, 2, kind=ip)
        if (n_dm == 0) return

        ! A = S^T Y on the full history
        flat_len = size(dm_cols, 1, kind=ip)
        call dgemm("T", "N", n_dm, n_dm, flat_len, 1.0_rp, dm_cols, flat_len, v_cols, &
                   flat_len, 0.0_rp, a, n_dm)

        ! symmetrize A
        a = 0.5_rp * (a + transpose(a))

    end subroutine build_a_part

    function channel_products(dm_cols, v_cols, rows, same, cross) result(products)
        !
        ! this function returns the products D_i^T V_j of the rows of particle channel
        ! i of density matrix difference columns with the rows of channel j of
        ! potential difference columns as the blocks (i, j) of a matrix over both
        ! channels, those within a channel if same and those across the channels if
        ! cross, while the others stay zero
        !
        real(rp), intent(in) :: dm_cols(:, :), v_cols(:, :)
        integer(ip), intent(in) :: rows(:, :)
        logical, intent(in) :: same, cross
        real(rp), allocatable :: products(:, :)

        integer(ip) :: n_diff, n_rows, i, j
        real(rp), allocatable :: dm_rows(:, :), v_rows(:, :), block(:, :)
        external :: dgemm

        ! number of history entries
        n_diff = size(dm_cols, 2, kind=ip)
        allocate(products(2 * n_diff, 2 * n_diff), block(n_diff, n_diff))
        products = 0.0_rp
        if (n_diff == 0) return

        ! multiply the copied rows of every pair of channels whose block is requested
        allocate(dm_rows, mold=dm_cols(rows(1, 1):rows(2, 1), :))
        allocate(v_rows, mold=v_cols(rows(1, 1):rows(2, 1), :))
        do i = 1, 2
            if (.not. (same .or. cross)) exit
            dm_rows = dm_cols(rows(1, i):rows(2, i), :)
            n_rows = size(dm_rows, 1, kind=ip)
            do j = 1, 2
                if ((i == j .and. .not. same) .or. (i /= j .and. .not. cross)) cycle
                v_rows = v_cols(rows(1, j):rows(2, j), :)
                call dgemm("T", "N", n_diff, n_diff, n_rows, 1.0_rp, dm_rows, n_rows, &
                           v_rows, n_rows, 0.0_rp, block, n_diff)
                products((i - 1) * n_diff + 1:i * n_diff, &
                         (j - 1) * n_diff + 1:j * n_diff) = block
            end do
        end do

    end function channel_products

    function build_a_transformed(dm_cols, v_cols, map, chol) result(a_t)
        !
        ! this function builds A = S^T Y for a single (linear or non-linear) part of
        ! the coupled potential-difference response and congruence-transforms it into
        ! the orthonormalized S-basis belonging to that part
        !
        real(rp), intent(in) :: dm_cols(:, :), v_cols(:, :), chol(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), allocatable :: a_t(:, :)

        integer(ip) :: n_diff
        real(rp), allocatable :: a(:, :)

        n_diff = size(dm_cols, 2, kind=ip)
        allocate(a(n_diff, n_diff))
        call build_a_part(dm_cols, v_cols, a)
        a_t = congruence_transform(a, map, chol)

    end function build_a_transformed

    function build_a_block_linear_os(same_products, opposite_products, map, chol) &
        result(a_block)
        !
        ! this function builds the dense, cross-channel-symmetrized open-shell A = S^T
        ! Y matrix of the linear response entering the MS-SP and MS-PSB contributions
        ! from the products of the density matrix differences with the same-spin
        ! response within every channel and with the opposite-spin response across the
        ! channels; the same-spin products, symmetrized, fill the per-channel diagonal
        ! blocks and the opposite-spin products, cross-symmetrized, the off-diagonal
        ! ones, and the result is congruence-transformed to the orthonormalized,
        ! rank-independent S-basis
        !
        real(rp), intent(in) :: same_products(:, :), opposite_products(:, :), chol(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), allocatable :: a_block(:, :)

        integer(ip) :: n_diff
        real(rp), allocatable :: a_full(:, :)

        ! number of history entries of every channel
        n_diff = size(same_products, 1, kind=ip) / 2

        ! symmetrize the same-spin blocks and cross-symmetrize the opposite-spin
        ! blocks exactly, since the opposite-spin potential difference is purely linear
        allocate(a_full, source=0.5_rp * (same_products + transpose(same_products)))
        a_full(1:n_diff, n_diff + 1:) = opposite_products(1:n_diff, n_diff + 1:)
        a_full(n_diff + 1:, 1:n_diff) = opposite_products(n_diff + 1:, 1:n_diff)
        call cross_symmetrize(a_full(1:n_diff, n_diff + 1:), &
                              a_full(n_diff + 1:, 1:n_diff))
        a_block = congruence_transform(a_full, map, chol)

    end function build_a_block_linear_os

    function build_a_block_nonlinear_os(dm_cols, v_nonlinear_cols, rows, map, chol) &
        result(a_block)
        !
        ! this function builds the open-shell A = S^T Y matrix of the non-linear
        ! response entering the MS-SP and MS-PSB contributions; the non-linear response
        ! has no opposite-spin counterpart to cross-symmetrize against, so it fills the
        ! per-channel diagonal blocks only, and the result is congruence-transformed to
        ! the orthonormalized, rank-independent S-basis
        !
        real(rp), intent(in) :: dm_cols(:, :), v_nonlinear_cols(:, :), chol(:, :)
        integer(ip), intent(in) :: rows(:, :), map(:)
        real(rp), allocatable :: a_block(:, :)

        integer(ip) :: n_diff, j
        real(rp), allocatable :: a_same(:, :, :), a_full(:, :), dm_rows(:, :), &
                                 v_nonlinear_rows(:, :)

        n_diff = size(dm_cols, 2, kind=ip)
        allocate(a_same(n_diff, n_diff, 2))
        allocate(dm_rows, mold=dm_cols(rows(1, 1):rows(2, 1), :))
        allocate(v_nonlinear_rows, mold=v_nonlinear_cols(rows(1, 1):rows(2, 1), :))
        do j = 1, 2
            ! copy the rows of the spin channel
            dm_rows = dm_cols(rows(1, j):rows(2, j), :)
            v_nonlinear_rows = v_nonlinear_cols(rows(1, j):rows(2, j), :)
            call build_a_part(dm_rows, v_nonlinear_rows, a_same(:, :, j))
        end do

        allocate(a_full(2 * n_diff, 2 * n_diff))
        a_full = 0.0_rp
        a_full(1:n_diff, 1:n_diff) = a_same(:, :, 1)
        a_full(n_diff + 1:2 * n_diff, n_diff + 1:2 * n_diff) = a_same(:, :, 2)
        deallocate(a_same)
        a_block = congruence_transform(a_full, map, chol)

    end function build_a_block_nonlinear_os

    subroutine cross_symmetrize(a12, a21)
        !
        ! this subroutine cross-symmetrizes two related off-diagonal blocks a12(i, k)
        ! and a21(k, i) of a larger matrix by averaging each with the transpose of the
        ! other, which is appropriate here since a12 and transpose(a21) are equal in
        ! exact arithmetic and any observed mismatch is therefore numerical noise
        !
        real(rp), intent(inout) :: a12(:, :), a21(:, :)

        real(rp), allocatable :: averaged(:, :)

        allocate(averaged, source=0.5_rp * (a12 + transpose(a21)))
        a12 = averaged
        a21 = transpose(averaged)

    end subroutine cross_symmetrize

    function truncated_eigval_inv(eig_vals, eig_val_thresh) result(eig_vals_inv)
        !
        ! this function returns a hard-truncated pseudoinverse: the exact inverse is
        ! kept for eigenvalues above the given threshold, while eigenvalues at or below
        ! it are discarded entirely rather than smoothly damped
        !
        real(rp), intent(in) :: eig_vals(:), eig_val_thresh
        real(rp) :: eig_vals_inv(size(eig_vals))

        where (abs(eig_vals) > eig_val_thresh)
            eig_vals_inv = 1.0_rp / eig_vals
        elsewhere
            eig_vals_inv = 0.0_rp
        end where

    end function truncated_eigval_inv

    function history_window(self) result(max_step)
        !
        ! this function returns the longest step, as the norm of a history column, that
        ! the non-linear system of the object may use: history_window_factor times the
        ! trust radius the record of the solver state holds, converted into a step
        ! length with the ratio of the Euclidean norm of the last step to its norm in
        ! the trust-region metric, which is 1 for a spherical trust region, and into a
        ! distance between density matrices with the factor sqrt(2), the change of a
        ! density matrix whose orbitals rotate by a small step being sqrt(2) times the
        ! norm of the step; without a state or before the solver set a trust radius,
        ! the whole history is used
        !
        class(density_qn_type), intent(in) :: self
        real(rp) :: max_step

        max_step = huge(1.0_rp)
        if (.not. associated(self%state)) return
        if (self%state%trust_radius <= 0.0_rp) return
        max_step = history_window_factor * sqrt(2.0_rp) * self%step_norm_ratio * &
                   self%state%trust_radius

    end function history_window

    function history_step_mask(dm_cols, max_step) result(keep)
        !
        ! this function returns, for every history column, whether the non-linear
        ! multisecant system may use it: the non-linear response is a secant whose
        ! error grows with the step length, so only the columns within the given step
        ! length are used
        !
        real(rp), intent(in) :: dm_cols(:, :), max_step
        logical, allocatable :: keep(:)

        integer(ip) :: n_list, i
        real(rp), external :: dnrm2

        n_list = size(dm_cols, 2, kind=ip)
        allocate(keep(n_list))
        do i = 1, n_list
            keep(i) = dnrm2(size(dm_cols, 1, kind=ip), dm_cols(:, i), 1_ip) <= max_step
        end do

    end function history_step_mask

    subroutine factorize_history(vecs, chol, map, n_accepted, keep)
        !
        ! this subroutine performs a pivoted, rank-revealing Cholesky factorization of
        ! the Gram matrix of a set of history vectors, taken on the Gram normalized to
        ! a unit diagonal so that the pivot order and the rank tolerance test genuine
        ! linear dependence rather than step length: the secant conditions are
        ! homogeneous, so rescaling a column with its response leaves the approximate
        ! Hessian unchanged, while a length-driven pivot would discard the newest,
        ! shortest steps as dependent purely for being small; the normalization is
        ! undone in the returned factor, so together with the map back to original
        ! indices any other history can be re-expressed in the same orthonormalized
        ! basis by a single triangular solve, without forming a metric inverse
        !
        ! keep optionally restricts which columns a caller trusts; omitting it uses the
        ! whole history, which is right for a response that is exact at any distance
        !
        use opentrustregion_core, only: numerical_zero

        real(rp), intent(in) :: vecs(:, :)
        real(rp), intent(out), allocatable :: chol(:, :)
        integer(ip), intent(out), allocatable :: map(:)
        integer(ip), intent(out) :: n_accepted
        logical, intent(in), optional :: keep(:)

        integer(ip) :: vec_len, n_vecs, i, j, info
        real(rp) :: tol
        real(rp), allocatable :: metric(:, :), work(:), col_norm(:)
        logical, allocatable :: usable(:)
        integer(ip), allocatable :: piv(:)
        external :: dsyrk, dpstrf

        vec_len = size(vecs, 1)
        n_vecs = size(vecs, 2)

        n_accepted = 0
        if (n_vecs == 0) then
            allocate(chol(0, 0), map(0))
            return
        end if

        ! generate the Gram matrix
        allocate(metric(n_vecs, n_vecs))
        metric = 0.0_rp
        call dsyrk("U", "T", n_vecs, vec_len, 1.0_rp, vecs, vec_len, 0.0_rp, metric, &
                   n_vecs)

        ! determine the norm of every step
        allocate(col_norm(n_vecs), usable(n_vecs))
        do j = 1, n_vecs
            col_norm(j) = sqrt(metric(j, j))
        end do

        ! check whether any steps are numerically vanishing
        usable = col_norm > numerical_zero * maxval(col_norm)
        if (present(keep)) usable = usable .and. keep

        ! normalize the usable steps to a unit diagonal, so that the pivoting ranks
        ! them by independence rather than by magnitude, and zero out the rest so that
        ! they are rejected rather than admitted with a zero pivot
        do j = 1, n_vecs
            do i = 1, j - 1
                if (.not. (usable(i) .and. usable(j))) then
                    metric(i, j) = 0.0_rp
                else
                    metric(i, j) = metric(i, j) / (col_norm(i) * col_norm(j))
                end if
            end do
            if (.not. usable(j)) then
                metric(j, j) = 0.0_rp
            else
                metric(j, j) = 1.0_rp
            end if
        end do

        ! tolerance for linear dependencies, relative to the unit diagonal
        tol = n_vecs * numerical_zero

        ! perform pivoted rank-revealing Cholesky
        allocate(piv(n_vecs), work(2 * n_vecs))
        call dpstrf("U", n_vecs, metric, n_vecs, piv, n_accepted, tol, work, info)

        ! shrink to the accepted block only and undo the normalization by scaling
        allocate(chol(n_accepted, n_accepted), map(n_accepted))
        chol = metric(1:n_accepted, 1:n_accepted)
        map = piv(1:n_accepted)
        do j = 1, n_accepted
            chol(:, j) = chol(:, j) * col_norm(map(j))
        end do

    end subroutine factorize_history

    subroutine rebase_dirs(dirs, map, chol, rebased)
        !
        ! this subroutine re-expresses a set of packed history-direction columns in the
        ! orthonormalized basis by selecting and reordering the accepted columns via
        ! map, then applying a single triangular solve by the Cholesky factor,
        ! equivalent to right-multiplying by the inverse of the (implicit)
        ! upper-triangular factor without ever forming that inverse explicitly
        !
        real(rp), intent(in) :: dirs(:, :), chol(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), intent(out) :: rebased(:, :)

        integer(ip) :: n_param, n_accepted, j
        external :: dtrsm

        n_param = size(dirs, 1)
        n_accepted = size(map)
        do j = 1, n_accepted
            rebased(:, j) = dirs(:, map(j))
        end do

        if (n_accepted > 0) call dtrsm("R", "U", "N", "N", n_param, n_accepted, &
                                       1.0_rp, chol, n_accepted, rebased, n_param)

    end subroutine rebase_dirs

    function congruence_transform(a, map, chol) result(a_tilde)
        !
        ! this function applies the congruence transformation A -> R^-T (P A P^T) R^-1,
        ! where P selects and reorders the rows/columns of A according to map and R is
        ! the Cholesky factor
        !
        real(rp), intent(in) :: a(:, :), chol(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), allocatable :: a_tilde(:, :)

        integer(ip) :: n_accepted, i, j
        external :: dtrsm

        n_accepted = size(map)
        allocate(a_tilde(n_accepted, n_accepted))
        do j = 1, n_accepted
            do i = 1, n_accepted
                a_tilde(i, j) = a(map(i), map(j))
            end do
        end do

        if (n_accepted > 0) then
            call dtrsm("R", "U", "N", "N", n_accepted, n_accepted, 1.0_rp, chol, &
                       n_accepted, a_tilde, n_accepted)
            call dtrsm("L", "U", "T", "N", n_accepted, n_accepted, 1.0_rp, chol, &
                       n_accepted, a_tilde, n_accepted)
        end if

    end function congruence_transform

    subroutine combine_channels(chol1, map1, chol2, map2, n_offset, chol_comb, map_comb)
        !
        ! this subroutine assembles a block-diagonal Cholesky factor and concatenated,
        ! offset index map from two independent per-channel history factorizations, so
        ! that a single rebase or congruence-transform call can act on data that
        ! combines both channels
        !
        real(rp), intent(in) :: chol1(:, :), chol2(:, :)
        integer(ip), intent(in) :: map1(:), map2(:), n_offset
        real(rp), intent(out), allocatable :: chol_comb(:, :)
        integer(ip), intent(out), allocatable :: map_comb(:)

        integer(ip) :: n1, n2, n_total

        n1 = size(map1)
        n2 = size(map2)
        n_total = n1 + n2
        allocate(chol_comb(n_total, n_total), map_comb(n_total))
        chol_comb = 0.0_rp
        chol_comb(1:n1, 1:n1) = chol1
        chol_comb(n1 + 1:n_total, n1 + 1:n_total) = chol2
        map_comb(1:n1) = map1
        map_comb(n1 + 1:n_total) = n_offset + map2

    end subroutine combine_channels

    subroutine get_ms_a_inv(dm_cols, v_cols, map, chol, a_inv, settings, error)
        !
        ! this subroutine computes the pseudoinverse multisecant SR1 matrix for a
        ! single part of a coupled potential-difference response, from the symmetrized
        ! A of that part congruence-transformed into its own orthonormalized S-basis
        !
        use opentrustregion_core, only: symm_mat_diag

        real(rp), intent(in) :: dm_cols(:, :), v_cols(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), intent(in) :: chol(:, :)
        real(rp), intent(out), allocatable :: a_inv(:, :)
        type(density_qn_settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error

        integer(ip) :: n_dm, n_accepted
        real(rp), allocatable :: a(:, :), a_tilde(:, :), eig_vecs(:, :), eig_vals(:), &
                                 eig_vals_inv(:), y_gram(:, :)
        real(rp) :: eig_val_thresh

        ! initialize error flag
        error = 0

        ! handle empty history
        n_dm = size(dm_cols, 2, kind=ip)
        n_accepted = size(map)
        if (n_dm == 0 .or. n_accepted == 0) then
            allocate(a_inv(n_accepted, n_accepted))
            a_inv = 0.0_rp
            return
        end if

        ! build and symmetrize A = S^T Y
        allocate(a(n_dm, n_dm))
        call build_a_part(dm_cols, v_cols, a)

        ! congruence-transform to the orthonormalized, rank-independent S-basis
        allocate(a_tilde, source=congruence_transform(a, map, chol))
        deallocate(a)

        ! perform spectral decomposition
        allocate(eig_vecs(n_accepted, n_accepted), eig_vals(n_accepted))
        call symm_mat_diag(a_tilde, eig_vals, eig_vecs, settings, error)
        if (error /= 0) return

        ! construct inverse, discarding only eigenvalues at the level of numerical
        ! noise relative to the largest one
        allocate(eig_vals_inv(n_accepted))
        eig_val_thresh = eig_val_noise_factor * maxval(abs(eig_vals)) * epsilon(1.0_rp)
        eig_vals_inv = truncated_eigval_inv(eig_vals, eig_val_thresh)

        ! discard directions failing the MS-SR1 skipping criterion
        allocate(y_gram, source=response_gram(v_cols, map, chol))
        call apply_ms_sr1_skip(eig_vals, eig_vecs, y_gram, eig_vals_inv)
        deallocate(y_gram)

        ! reassemble the pseudoinverse
        a_inv = spectral_to_dense(eig_vecs, eig_vals_inv)

    end subroutine get_ms_a_inv

    subroutine get_ms_jk_inv(a_coulomb, a_exchange, no_exchange, map, chol, a_inv, &
                             settings, error)
        !
        ! this subroutine returns the coupling of the multisecant SR1 term of the
        ! linear potential, diag(A_J^+, -A_K^+) for the Coulomb and exact-exchange
        ! potential difference directions [Y_J, Y_K] rebased into the orthonormalized
        ! S-basis, or A_J^+ for Y_J alone without exact exchange, where A_J = S^T Y_J
        ! and A_K = S^T Y_K
        !
        ! the term is the difference of a Coulomb and an exact-exchange term rather
        ! than a single term of the linear kernel: both kernels are positive
        ! semidefinite, so that each term lies between zero and its kernel and a small
        ! eigenvalue of its A only comes with a small response, which the indefinite
        ! linear kernel cannot guarantee
        !
        ! both A are congruence-transformed into the orthonormalized S-basis and
        ! inverted on their eigenvalues above a noise floor relative to the larger of
        ! both spectra, so that an exact-exchange A of rounding noise is never inverted
        !
        use opentrustregion_core, only: symm_mat_diag

        real(rp), intent(in) :: a_coulomb(:, :), a_exchange(:, :), chol(:, :)
        logical, intent(in) :: no_exchange
        integer(ip), intent(in) :: map(:)
        real(rp), intent(out), allocatable :: a_inv(:, :)
        type(density_qn_settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error

        integer(ip) :: n_accepted, i
        real(rp) :: eig_val_thresh
        real(rp), allocatable :: a_tilde_coulomb(:, :), a_tilde_exchange(:, :), &
                                 eig_vals_coulomb(:), eig_vals_exchange(:), &
                                 eig_vecs_coulomb(:, :), eig_vecs_exchange(:, :), &
                                 eig_vals_inv_coulomb(:), eig_vals_inv_exchange(:)

        ! initialize error flag
        error = 0

        ! handle empty history
        n_accepted = size(map)
        if (n_accepted == 0) then
            allocate(a_inv(0, 0))
            return
        end if

        ! congruence-transform both A to the orthonormalized, rank-independent S-basis,
        ! enforcing the symmetry they have in exact arithmetic
        allocate(a_tilde_coulomb, source=congruence_transform(a_coulomb, map, chol))
        a_tilde_coulomb = 0.5_rp * (a_tilde_coulomb + transpose(a_tilde_coulomb))
        allocate(a_tilde_exchange, source=congruence_transform(a_exchange, map, chol))
        a_tilde_exchange = 0.5_rp * (a_tilde_exchange + transpose(a_tilde_exchange))

        ! perform spectral decompositions
        allocate( &
            eig_vals_coulomb(n_accepted), eig_vecs_coulomb(n_accepted, n_accepted), &
            eig_vals_exchange(n_accepted), eig_vecs_exchange(n_accepted, n_accepted))
        call symm_mat_diag(a_tilde_coulomb, eig_vals_coulomb, eig_vecs_coulomb, &
                           settings, error)
        if (error /= 0) return
        call symm_mat_diag(a_tilde_exchange, eig_vals_exchange, eig_vecs_exchange, &
                           settings, error)
        if (error /= 0) return

        ! invert the eigenvalues above the noise floor, which positive semidefinite
        ! matrices only fall below by rounding
        eig_val_thresh = eig_val_noise_factor * epsilon(1.0_rp) * max( &
            maxval(abs(eig_vals_coulomb)), maxval(abs(eig_vals_exchange)))
        allocate(eig_vals_inv_coulomb(n_accepted), eig_vals_inv_exchange(n_accepted))
        eig_vals_inv_coulomb = 0.0_rp
        eig_vals_inv_exchange = 0.0_rp
        do i = 1, n_accepted
            if (eig_vals_coulomb(i) > eig_val_thresh) &
                eig_vals_inv_coulomb(i) = 1.0_rp / eig_vals_coulomb(i)
            if (eig_vals_exchange(i) > eig_val_thresh) &
                eig_vals_inv_exchange(i) = 1.0_rp / eig_vals_exchange(i)
        end do

        ! assemble the coupling, without the exact-exchange term if there is no exact
        ! exchange
        if (no_exchange) then
            a_inv = spectral_to_dense(eig_vecs_coulomb, eig_vals_inv_coulomb)
        else
            allocate(a_inv(2 * n_accepted, 2 * n_accepted))
            a_inv = 0.0_rp
            a_inv(:n_accepted, :n_accepted) = &
                spectral_to_dense(eig_vecs_coulomb, eig_vals_inv_coulomb)
            a_inv(n_accepted + 1:, n_accepted + 1:) = &
                -spectral_to_dense(eig_vecs_exchange, eig_vals_inv_exchange)
        end if

    end subroutine get_ms_jk_inv

    function response_gram(v_cols, map, chol) result(y_gram)
        !
        ! this function returns the Gram matrix of the response history rebased into
        ! the orthonormalized S-basis, so that the squared norm of the response along
        ! an eigenvector v of the congruence-transformed A is v^T y_gram v
        !
        real(rp), intent(in) :: v_cols(:, :), chol(:, :)
        integer(ip), intent(in) :: map(:)
        real(rp), allocatable :: y_gram(:, :)

        integer(ip) :: n_dm, flat_len
        real(rp), allocatable :: gram(:, :)
        external :: dgemm

        n_dm = size(v_cols, 2, kind=ip)
        flat_len = size(v_cols, 1, kind=ip)
        allocate(gram(n_dm, n_dm))
        call dgemm("T", "N", n_dm, n_dm, flat_len, 1.0_rp, v_cols, flat_len, v_cols, &
                   flat_len, 0.0_rp, gram, n_dm)
        y_gram = congruence_transform(gram, map, chol)

    end function response_gram

    subroutine apply_ms_sr1_skip(eig_vals, eig_vecs, y_gram, eig_vals_inv)
        !
        ! this subroutine applies the multisecant analogue of the SR1 skipping
        ! criterion: an eigenvalue of the congruence-transformed A plays the role of
        ! the classical denominator s^T (y - H s), and a direction is discarded when it
        ! is small against the norm of the response it divides; the direction has unit
        ! norm in the orthonormalized S-basis, so the ratio is a dimensionless angle
        !
        real(rp), intent(in) :: eig_vals(:), eig_vecs(:, :), y_gram(:, :)
        real(rp), intent(inout) :: eig_vals_inv(:)

        integer(ip) :: i, n
        real(rp) :: y_norm
        real(rp), allocatable :: temp(:)
        real(rp), external :: ddot
        external :: dgemv

        n = size(eig_vals)
        allocate(temp(n))
        do i = 1, n
            call dgemv("N", n, n, 1.0_rp, y_gram, n, eig_vecs(:, i), 1_ip, 0.0_rp, &
                       temp, 1_ip)
            y_norm = sqrt(max(ddot(n, eig_vecs(:, i), 1_ip, temp, 1_ip), 0.0_rp))
            if (abs(eig_vals(i)) < ms_sr1_skip_thresh * y_norm) eig_vals_inv(i) = 0.0_rp
        end do

    end subroutine apply_ms_sr1_skip

    function spectral_to_dense(eigvecs, eigvals) result(mat)
        !
        ! this function returns the dense symmetric matrix V * diag(lambda) * V^T,
        ! which for orthonormal columns of V is the one with these eigenvectors and
        ! eigenvalues
        !
        real(rp), intent(in) :: eigvecs(:, :), eigvals(:)
        real(rp), allocatable :: mat(:, :)

        integer(ip) :: n, i
        real(rp), allocatable :: scaled(:, :)
        external :: dgemm

        n = size(eigvecs, 1)
        allocate(scaled(n, n), mat(n, n))
        scaled = eigvecs
        do i = 1, n
            scaled(:, i) = scaled(:, i) * eigvals(i)
        end do
        call dgemm("N", "T", n, n, n, 1.0_rp, scaled, n, eigvecs, n, 0.0_rp, mat, n)

    end function spectral_to_dense

    function weighted_dirs_overlap(left_dirs, right_dirs, divisors) result(overlap)
        !
        ! this function returns the overlap left_dirs^T D^-1 right_dirs of two sets of
        ! directions weighted by the inverse of the diagonal D given by its divisors
        !
        real(rp), intent(in) :: left_dirs(:, :), right_dirs(:, :), divisors(:)
        real(rp), allocatable :: overlap(:, :)

        integer(ip) :: n_param, n_left, n_right, block_rows, first, n_rows, j
        real(rp), allocatable :: weighted_left(:, :), right_rows(:, :)
        external :: dgemm

        ! get dimensions
        n_param = size(divisors, kind=ip)
        n_left = size(left_dirs, 2, kind=ip)
        n_right = size(right_dirs, 2, kind=ip)

        ! accumulate over blocks of rows with as many entries as a single direction, so
        ! that the weighted directions are only formed block by block, while every
        ! direction is still read once
        block_rows = (n_param - 1) / max(n_left, 1_ip) + 1
        allocate(weighted_left(block_rows, n_left), right_rows(block_rows, n_right), &
                 overlap(n_left, n_right))
        overlap = 0.0_rp
        do first = 1, n_param, block_rows
            n_rows = min(block_rows, n_param - first + 1)
            do j = 1, n_rows
                weighted_left(j, :) = left_dirs(first + j - 1, :) / &
                                      divisors(first + j - 1)
            end do
            right_rows(:n_rows, :) = right_dirs(first:first + n_rows - 1, :)
            call dgemm("T", "N", n_left, n_right, n_rows, 1.0_rp, weighted_left, &
                       block_rows, right_rows, block_rows, 1.0_rp, overlap, n_left)
        end do

    end function weighted_dirs_overlap

    function find_trial(self, kappa) result(i_entry)
        !
        ! this function returns the history entry of the trial point a step leads to
        ! among those the objective function added since the orbitals last moved, the
        ! entries holding a step, by comparing the step with theirs exactly, and zero
        ! if it leads to none of them
        !
        class(density_qn_type), intent(in) :: self
        real(rp), intent(in) :: kappa(:)
        integer(ip) :: i_entry

        do i_entry = 1, size(self%history, kind=ip)
            if (.not. allocated(self%history(i_entry)%step)) cycle
            if (all(self%history(i_entry)%step == kappa)) return
        end do
        i_entry = 0

    end function find_trial

    subroutine difference_columns(self, quantity, cols, error)
        !
        ! this subroutine returns the history columns of a quantity, the triangles of
        ! the differences of the history entries from the current point, the newest
        ! first; every difference is read into its column directly
        !
        class(density_qn_type), intent(in) :: self
        integer(ip), intent(in) :: quantity
        real(rp), intent(out), allocatable, target :: cols(:, :)
        integer(ip), intent(out) :: error

        integer(ip) :: n_tri, n_particle, n_list, i
        real(rp), pointer, contiguous :: col(:, :)

        ! initialize error flag
        error = 0

        ! size of the triangle of a matrix in the history basis and numbers of particle
        ! channels and history entries
        n_tri = self%n_hist * (self%n_hist + 1) / 2
        n_particle = self%orbitals%n_particle
        n_list = size(self%history, kind=ip)

        ! write every difference into its column through a view of the column as the
        ! triangles of every particle channel
        allocate(cols(n_tri * n_particle, n_list))
        do i = 1, n_list
            col(1:n_tri, 1:n_particle) => cols(:, i)
            call self%read_difference(i, quantity, col, error)
            if (error /= 0) return
        end do

    end subroutine difference_columns

    subroutine read_difference(self, i_entry, quantity, difference, error)
        !
        ! this subroutine returns the triangles of the difference of a quantity of a
        ! history entry from that of the current point for every particle channel, of
        ! the density matrix, the Coulomb, exact-exchange or non-linear potential or
        ! the linear potential, the Coulomb minus the exact-exchange potential; the
        ! entry is read into the difference directly, from which the current point is
        ! then subtracted
        !
        class(density_qn_type), intent(in) :: self
        integer(ip), intent(in) :: i_entry, quantity
        real(rp), intent(out) :: difference(:, :)
        integer(ip), intent(out) :: error

        real(rp), allocatable :: exchange(:, :)

        ! read the quantity of the entry and subtract that of the current point
        select case (quantity)
        case (dm_quantity)
            call self%read_entry(i_entry, dm=difference, error=error)
            difference = difference - self%dm_current
        case (coulomb_quantity)
            call self%read_entry(i_entry, v_coulomb=difference, error=error)
            difference = difference - self%v_coulomb
        case (exchange_quantity)
            call self%read_entry(i_entry, v_exchange=difference, error=error)
            difference = difference - self%v_exchange
        case (nonlinear_quantity)
            call self%read_entry(i_entry, v_nonlinear=difference, error=error)
            difference = difference - self%v_nonlinear
        case (linear_quantity)
            allocate(exchange, mold=difference)
            call self%read_entry(i_entry, v_coulomb=difference, v_exchange=exchange, &
                                 error=error)
            difference = (difference - exchange) - (self%v_coulomb - self%v_exchange)
        end select

    end subroutine read_difference

    subroutine read_entry(self, i_entry, dm, v_coulomb, v_exchange, v_nonlinear, error)
        !
        ! this subroutine returns the triangles of the requested quantities of a
        ! history entry, its density matrix and its Coulomb, exact-exchange and
        ! non-linear potentials, zero for a potential the entry marks as vanishing,
        ! from memory or, with the history on disk, from the file of the history, in
        ! which the triangles of the entry follow one another in this order from its
        ! position, those of vanishing potentials left out
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: iso_fortran_env, only: file_storage_size

        class(density_qn_type), intent(in) :: self
        integer(ip), intent(in) :: i_entry
        real(rp), intent(out), optional :: dm(:, :), v_coulomb(:, :), &
                                           v_exchange(:, :), v_nonlinear(:, :)
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        associate (point => self%history(i_entry))
            ! a potential the entry marks as vanishing is zero
            if (present(v_exchange) .and. point%exchange_vanishes) v_exchange = 0.0_rp
            if (present(v_nonlinear) .and. point%nonlinear_vanishes) &
                v_nonlinear = 0.0_rp

            ! triangles held in memory
            if (.not. self%settings%history_on_disk) then
                if (present(dm)) dm = point%dm
                if (present(v_coulomb)) v_coulomb = point%v_coulomb
                if (present(v_exchange) .and. .not. point%exchange_vanishes) &
                    v_exchange = point%v_exchange
                if (present(v_nonlinear) .and. .not. point%nonlinear_vanishes) &
                    v_nonlinear = point%v_nonlinear
                return
            end if

            ! triangles in the file, behind those of the quantities written before
            if (present(dm)) call read_triangle(dm, 0_int64)
            if (error == 0 .and. present(v_coulomb)) &
                call read_triangle(v_coulomb, 1_int64)
            if (error == 0 .and. present(v_exchange) .and. &
                .not. point%exchange_vanishes) call read_triangle(v_exchange, 2_int64)
            if (error == 0 .and. present(v_nonlinear) .and. &
                .not. point%nonlinear_vanishes) call read_triangle( &
                    v_nonlinear, merge(2_int64, 3_int64, point%exchange_vanishes))
        end associate

    contains

        subroutine read_triangle(triangle, n_before)
            !
            ! this subroutine reads the triangles of a quantity of the entry from the
            ! file, behind those of the given number of quantities written before
            !
            real(rp), intent(out) :: triangle(:, :)
            integer(int64), intent(in) :: n_before

            integer :: io_status

            read(self%history_file%unit, pos=self%history(i_entry)%position + &
                 n_before * size(triangle, kind=int64) * storage_size(triangle) / &
                 file_storage_size, iostat=io_status) triangle
            if (io_status /= 0) then
                call self%settings%log("Density QN history could not be read from "// &
                                       "its file.", verbosity_error, .true.)
                error = 1
                call add_error_origin(error, self%error_origin, self%settings)
            end if

        end subroutine read_triangle

    end subroutine read_entry

    function history_channel_rows(self) result(rows)
        !
        ! this function returns the rows every particle channel occupies in a history
        ! column, which holds the triangle of the full difference matrix of every
        ! channel in the history basis
        !
        use otr_common, only: channel_rows

        class(density_qn_type), intent(in) :: self
        integer(ip), allocatable :: rows(:, :)

        rows = channel_rows( &
            spread(self%n_hist * (self%n_hist + 1) / 2, 1, self%orbitals%n_particle))

    end function history_channel_rows

    subroutine prepend(self, dm, v_coulomb, v_exchange, v_nonlinear, error, step)
        !
        ! this subroutine prepends an entry of the triangles of a density matrix and
        ! its potentials, of which an exact-exchange or non-linear potential that
        ! vanishes is marked as vanishing rather than stored, and, for a trial point,
        ! the step leading to it to the history, which holds the triangles of the entry
        ! or, with the history on disk, writes them to the end of its file, opened with
        ! the first entry, and holds only their position; the existing entries are
        ! moved rather than copied, so that adding an entry only copies the new
        ! triangles, and a failed write leaves the history unchanged
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin
        use, intrinsic :: iso_fortran_env, only: file_storage_size

        class(density_qn_type), intent(inout) :: self
        real(rp), intent(in) :: dm(:, :), v_coulomb(:, :), v_exchange(:, :), &
                                v_nonlinear(:, :)
        integer(ip), intent(out) :: error
        real(rp), intent(in), optional :: step(:)

        integer(ip) :: i
        integer :: io_status
        integer(int64) :: n_written
        type(history_entry_type), allocatable :: extended(:)

        ! initialize error flag
        error = 0

        ! new entry first, with the marks of its vanishing potentials and its step
        allocate(extended(size(self%history) + 1))
        extended(1)%exchange_vanishes = all(v_exchange == 0.0_rp)
        extended(1)%nonlinear_vanishes = all(v_nonlinear == 0.0_rp)
        if (present(step)) extended(1)%step = step

        ! triangles of the entry held in memory or written to the end of the file of
        ! the history
        if (self%settings%history_on_disk) then
            if (.not. self%history_file%opened) then
                open(newunit=self%history_file%unit, status="scratch", &
                     access="stream", form="unformatted", action="readwrite", &
                     iostat=io_status)
                if (io_status /= 0) then
                    call self%settings%log("File of the density QN history could "// &
                                           "not be opened.", verbosity_error, .true.)
                    error = 1
                    call add_error_origin(error, self%error_origin, self%settings)
                    return
                end if
                self%history_file%opened = .true.
            end if
            extended(1)%position = self%history_file%end
            write(self%history_file%unit, pos=extended(1)%position, &
                  iostat=io_status) dm, v_coulomb
            if (io_status == 0 .and. .not. extended(1)%exchange_vanishes) &
                write(self%history_file%unit, iostat=io_status) v_exchange
            if (io_status == 0 .and. .not. extended(1)%nonlinear_vanishes) &
                write(self%history_file%unit, iostat=io_status) v_nonlinear
            if (io_status /= 0) then
                call self%settings%log("Density QN history could not be written to "// &
                                       "its file.", verbosity_error, .true.)
                error = 1
                call add_error_origin(error, self%error_origin, self%settings)
                return
            end if
            n_written = 2
            if (.not. extended(1)%exchange_vanishes) n_written = n_written + 1
            if (.not. extended(1)%nonlinear_vanishes) n_written = n_written + 1
            self%history_file%end = self%history_file%end + n_written * size( &
                dm, kind=int64) * storage_size(dm) / file_storage_size
        else
            extended(1)%dm = dm
            extended(1)%v_coulomb = v_coulomb
            if (.not. extended(1)%exchange_vanishes) extended(1)%v_exchange = v_exchange
            if (.not. extended(1)%nonlinear_vanishes) &
                extended(1)%v_nonlinear = v_nonlinear
        end if

        ! existing entries in their order behind the new one
        do i = 1, size(self%history, kind=ip)
            call move_alloc(self%history(i)%dm, extended(i + 1)%dm)
            call move_alloc(self%history(i)%v_coulomb, extended(i + 1)%v_coulomb)
            call move_alloc(self%history(i)%v_exchange, extended(i + 1)%v_exchange)
            call move_alloc(self%history(i)%v_nonlinear, extended(i + 1)%v_nonlinear)
            call move_alloc(self%history(i)%step, extended(i + 1)%step)
            extended(i + 1)%exchange_vanishes = self%history(i)%exchange_vanishes
            extended(i + 1)%nonlinear_vanishes = self%history(i)%nonlinear_vanishes
            extended(i + 1)%position = self%history(i)%position
        end do
        call move_alloc(extended, self%history)

    end subroutine prepend

    subroutine close_history_file(file)
        !
        ! this subroutine closes the file of a history on disk when the file is
        ! finalized, which deletes the scratch file and frees its space
        !
        type(history_file_type), intent(inout) :: file

        if (file%opened) close(file%unit)
        file%opened = .false.

    end subroutine close_history_file

    function upper_to_triangle(matrix) result(triangle)
        !
        ! this function returns the upper triangles of the symmetric matrices of every
        ! particle channel with the off-diagonal elements scaled by sqrt(2), whose dot
        ! products are the Frobenius inner products of the matrices and which take half
        ! their memory, from their upper triangles, one contiguous column at a time;
        ! the strictly lower triangles, which equal the upper ones up to rounding, are
        ! not read
        !
        real(rp), intent(in) :: matrix(:, :, :)
        real(rp), allocatable :: triangle(:, :)

        real(rp), parameter :: sqrt2 = sqrt(2.0_rp)

        integer(ip) :: n, j, k, idx

        ! size of the matrices
        n = size(matrix, 1, kind=ip)

        ! scale the off-diagonal elements of every column of the upper triangle,
        ! followed by its diagonal element
        allocate(triangle(n * (n + 1) / 2, size(matrix, 3)))
        do k = 1, size(matrix, 3, kind=ip)
            idx = 0
            do j = 1, n
                triangle(idx + 1:idx + j - 1, k) = sqrt2 * matrix(:j - 1, j, k)
                triangle(idx + j, k) = matrix(j, j, k)
                idx = idx + j
            end do
        end do

    end function upper_to_triangle

    subroutine triangle_to_upper(triangle, matrix)
        !
        ! this subroutine fills the upper triangle of a symmetric matrix, the part BLAS
        ! reads for symmetric products (dsymm), from its upper triangle with the
        ! off-diagonal elements scaled by sqrt(2), as upper_to_triangle returns it, one
        ! contiguous column at a time; the strictly lower triangle is left undefined
        !
        real(rp), intent(in) :: triangle(:)
        real(rp), intent(out) :: matrix(:, :)

        real(rp), parameter :: inv_sqrt2 = 1.0_rp / sqrt(2.0_rp)

        integer(ip) :: n, j, idx

        ! size of the matrix
        n = size(matrix, 1, kind=ip)

        ! unscale every column of the upper triangle, followed by its diagonal element
        idx = 0
        do j = 1, n
            matrix(:j - 1, j) = inv_sqrt2 * triangle(idx + 1:idx + j - 1)
            matrix(j, j) = triangle(idx + j)
            idx = idx + j
        end do

    end subroutine triangle_to_upper

end module otr_density_qn
