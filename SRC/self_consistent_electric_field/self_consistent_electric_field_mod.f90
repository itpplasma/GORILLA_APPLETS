module self_consistent_electric_field_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
   
contains

subroutine calc_self_consistent_electric_field

    use orbit_timestep_gorilla_mod, only: initialize_gorilla
    use constants, only: ev2erg,pi,echarge
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    use tetra_grid_settings_mod, only: grid_kind
    use tetra_grid_mod, only: ntetr, verts_sthetaphi
    use gorilla_settings_mod, only: ispecies
    use gorilla_applets_settings_mod, only: i_option
    use field_mod, only: ipert
    use volume_integrals_and_sqrt_g_mod, only: calc_volume_integrals_in_flux_coordinates
    use gorilla_applets_types_mod, only: moment_specs, counter, c, in, start, s, output, weights, ep, one_d
    use utils_write_data_to_files_mod, only: write_data_to_files, give_file_names, unlink_files
    use utils_data_pre_and_post_processing_mod, only: set_seed_for_random_numbers, &
    get_ipert, set_moment_specifications, initialise_output, initialize_exit_data, calc_poloidal_flux, &
    fourier_transform_moments
    use utils_scef_input_mod, only: read_self_consistent_electric_field_inp_into_type, print_errors_for_bad_inputs
    use utils_scef_particle_init_mod, only: calc_starting_conditions, calc_desired_density_profile, &
    initialize_particle_source, update_particle_source, write_particle_source, read_restart_particle_source
    use utils_scef_electric_potential_mod, only: allocate_electric_potential_type, initialize_flux_shell_grid, &
    delete_scef_output_files, initialize_3d_update_grid, read_restart_phi
    use utils_scef_diffusion_mod, only: calc_diffusion_coefficients

    integer :: species, source_step, n_converged

    call set_seed_for_random_numbers
    call read_self_consistent_electric_field_inp_into_type
    call get_ipert()
    call initialize_gorilla(i_option,ipert)
    
    call set_moment_specifications
    call initialise_output
    call calc_volume_integrals_in_flux_coordinates
    s%temperature = in%energy_eV

    !if (.not.in%boole_static_ne) call calc_electron_diffusion_coefficients

    call initialize_flux_shell_grid
    if (in%n_source_updates.gt.0) call calc_desired_density_profile   !target density only matters for source tuning
    call initialize_particle_source
    call calc_poloidal_flux(verts_sthetaphi)
    call allocate_electric_potential_type
    !Restart files are read before delete_scef_output_files, which would remove them if they lie in the run directory
    if (len_trim(in%restart_source_file).gt.0) call read_restart_particle_source
    if (len_trim(in%restart_phi_file).gt.0) call read_restart_phi
    call give_file_names
    call unlink_files
    call delete_scef_output_files
    call print_errors_for_bad_inputs
    if ((in%update_dimension.eq.3) .or. in%boole_write_3d_update) call initialize_3d_update_grid

    !Prep diffusion coefficients once per species that will use the random walk.
    !Skipping this step reuses the cached A_and_B_species<species>.dat if present.
    do species = 1,2
        if ((.not.in%boole_honest_tracing(species)).and.in%boole_recompute_D(species)) then
            call calc_diffusion_coefficients(species)
        endif
    enddo
    if (in%diffusion_scan_s0.gt.0.0_dp) then
        print*, 'diffusion_scan_s0 > 0: calibration of a single flux surface done, skipping the SCEF iterations'
        return
    endif
    call initialize_exit_data   !after the calibration, which sizes exit_data for its own test particles

    !n_source_updates = 0 runs a single SCEF round with the fixed source set in initialize_particle_source.
    !particle_source_<k>.dat holds the source used in round k (plus the state after the final update).
    call write_particle_source(1)
    n_converged = 0
    do source_step = 1, max(in%n_source_updates, 1)
        if (in%boole_static_ne) call calc_starting_conditions   !fresh weights (source may have changed since last iter)
        call run_scef_iterations(source_step)
        if (in%n_source_updates.gt.0) then
            call update_particle_source
            call write_particle_source(source_step + 1)
        endif
        !Noise-based stop: source residual and quasineutrality mismatch both within noise_tolerance_factor
        !of their noise levels, in two consecutive source steps
        if ((in%noise_tolerance_factor.gt.0.0_dp) .and. (in%n_source_updates.gt.0)) then
            if ((one_d%source_residual.le.in%noise_tolerance_factor*one_d%source_residual_noise) .and. &
                (one_d%mismatch.le.in%noise_tolerance_factor*one_d%mismatch_noise)) then
                n_converged = n_converged + 1
            else
                n_converged = 0
            endif
            if ((n_converged.ge.2) .and. (source_step.lt.in%n_source_updates)) then
                print*, 'source step ', source_step, ': converged within the noise (twice in a row), stopping'
                exit
            endif
        endif
    enddo

    if (moment_specs%n_moments.gt.0) call fourier_transform_moments
    call write_data_to_files

    if (in%boole_precalc_collisions) print*, "maxcol = ", c%maxcol
    print*, 'Number of lost ions',counter%lost_particles
    print*, 'average number of pushings = ', counter%tetr_pushings/in%n_particles
    print*, 'average number of toroidal revolutions = ', counter%phi_0_mappings/in%n_particles
    print*, 'average number of integration steps = ', counter%integration_steps/in%n_particles
    PRINT*, 'ion mass = ', start%particle_mass(1)
    PRINT*, 'absolute value of ion velocity = ', start%v0(1)
    PRINT*, 'ion charge = ', start%particle_charge(1)
    PRINT*, 'temperature = ', ev2erg*in%energy_eV
    print*, 'energy in eV = ', in%energy_eV
    print*, 'tracing time in seconds = ', in%time_step
    if((grid_kind.eq.2).or.(grid_kind.eq.3)) then
         print*, 'number of times that particles were pushed across the inside hole = ', counter%lost_inside
    endif
    print*, 'Average abs Delta Phi at all the electric potential updates = ', ep%average_abs_phi_elec_from_rho
    print*, sum(weights%w(:,1))/(in%num_particles*in%density*sum(output%prism_volumes(:)))
    print*, sum(output%prism_volumes(:)*output%prism_moments(1,:,1))/(sum(output%prism_volumes(:))*in%density)

end subroutine calc_self_consistent_electric_field

subroutine run_scef_iterations(source_step)

    !One round of self-consistent electric-field iterations: for the current
    !source and particle initialisation, push both species n_electric_potential_updates
    !times and update the electric potential each time. source_step is the source-update
    !iteration index, passed to perform_electric_potential_update for file naming.

    use gorilla_applets_types_mod, only: in, ep, output, exit_data, one_d, start, dc
    use tetra_grid_settings_mod, only: grid_size
    use utils_data_pre_and_post_processing_mod, only: prepare_next_round_of_parallelised_particle_pushing, &
    calc_collision_coefficients_for_all_tetrahedra, normalise_prism_moments_and_prism_moments_squared, &
    initialize_exit_data
    use utils_scef_particle_init_mod, only: calc_starting_conditions
    use utils_scef_particle_pushing_mod, only: parallelised_particle_pushing
    use utils_scef_diffusion_mod, only: calc_diffusion_coefficients
    use utils_scef_electric_potential_mod, only: perform_electric_potential_update, calc_quasineutrality_mismatch, print_data
    use utils_scef_diffusion_mod, only: calc_density_via_random_walk, apply_rw_ghost_layer
    use utils_scef_particle_pushing_mod, only: set_ion_krook_layer

    integer, intent(in) :: source_step
    integer :: i, species, n_at_limit
    real(dp) :: mismatch
    logical :: boole_allow_early_exit, boole_converged, boole_last_update, boole_ion_layer
    complex(dp), dimension(:), allocatable :: refill_prism

    !Intermediate source steps only need a field good enough for the next source update, so they
    !may stop once quasineutral; the last (or only) source step always runs all updates.
    boole_allow_early_exit = (source_step.lt.in%n_source_updates) .and. &
                             ((in%quasineutrality_tol.gt.0.0_dp) .or. (in%noise_tolerance_factor.gt.0.0_dp))

    boole_ion_layer = in%ion_krook_rate.gt.0.0_dp

    do i = 1, max(in%n_electric_potential_updates,1)
        !Optional recalibration of the random-walk A,B in the current field (the first update uses the
        !calibration done before the loop): recalibration_mode 1 before the first update of every later
        !source step, 2 before every later update. The calibration reallocates start, weights and exit_data
        !for its own test particles; initialize_exit_data and calc_starting_conditions restore them, exactly
        !as after the initial calibration.
        if (((in%recalibration_mode.eq.1) .and. (source_step.gt.1) .and. (i.eq.1)) .or. &
            ((in%recalibration_mode.eq.2) .and. ((source_step.gt.1).or.(i.gt.1)))) then
            do species = 1,2
                if ((.not.in%boole_honest_tracing(species)).and.in%boole_recompute_D(species)) then
                    print*, 'recalibrating A,B of species ', species, ' before update ', i, ' of source step ', source_step
                    call calc_diffusion_coefficients(species)
                    call save_calibration_files(species, source_step, i)
                    !the walk caches the drift rest r and dB/ds of the file it read first; reread the new one
                    dc%boole_cached_data_loaded(species) = .false.
                endif
            enddo
            call initialize_exit_data
        endif
        if (.not.in%boole_static_ne) call calc_starting_conditions
        if (in%boole_write_response_matrix) then
            if (.not.allocated(one_d%response)) allocate(one_d%response(grid_size(1),grid_size(1),2))
            one_d%response = 0.0_dp
        endif
        do species = 1,2 !trace electrons and ions
            if ((species.eq.2).and.(in%boole_static_ne)) cycle
            call prepare_next_round_of_parallelised_particle_pushing(species)
            if (.not.in%boole_honest_tracing(species)) then
                call calc_density_via_random_walk(species)
            else
                if (in%boole_collisions) call calc_collision_coefficients_for_all_tetrahedra(species)
                if (boole_ion_layer .and. (species.eq.1)) call set_ion_krook_layer(ghost_wall_s(), in%ion_krook_rate)
                call parallelised_particle_pushing(species,i,boole_diffusion_coefficient=.false.)
                call set_ion_krook_layer(1.0_dp, 0.0_dp)
                !common time_step for both species (not their tracing-time limits start%t), as assumed by the
                !exit-time correction below and by the random walk, which normalises by time_step as well
                call normalise_prism_moments_and_prism_moments_squared(species, time_in=in%time_step)
                ep%mean_exit_time(species) = sum(exit_data%t_confined(:, species))/in%num_particles
                !markers stopped at the tracing time limit (still confined): their density is cut off there
                n_at_limit = count(exit_data%t_confined(:, species).ge.(1.0_dp - 1.0d-10)*start%t(species))
                print*, 'species ', species, ': ', n_at_limit, ' of ', in%num_particles, &
                        ' markers reached the tracing time limit ', start%t(species), ' s, share of the tracing time: ', &
                        sum(exit_data%t_confined(:, species), mask=exit_data%t_confined(:, species) &
                            .ge.(1.0_dp - 1.0d-10)*start%t(species))/max(sum(exit_data%t_confined(:, species)), tiny(1.0_dp)), &
                        ', longest: ', maxval(exit_data%t_confined(:, species)), ' s'
            endif
        enddo

        if (in%boole_write_response_matrix) call write_response_matrices(source_step, i)

        !Refill of the Krook ion layer (absolute densities, added after the exit-time correction below)
        if (boole_ion_layer) call push_ion_refill_markers(i, ghost_wall_s(), refill_prism)

        !prism_moments are normalised by in%time_step, but each particle only lives its own exit time.
        !Rescale by in%time_step / max(mean_exit_time) uniformly across both species so the resulting
        !densities represent what a continuous source would produce at steady state. Uniform scaling
        !(not per-species) is essential: a per-species correction would force n_i = n_e and short-circuit
        !the ambipolar feedback that drives the self-consistent electric field.
        ep%exit_time_correction = 1.0_dp
        if (max(ep%mean_exit_time(1), ep%mean_exit_time(2)) > 0.0_dp) then
            ep%exit_time_correction = in%time_step / max(ep%mean_exit_time(1), ep%mean_exit_time(2))
        endif
        do species = 1,2
            if ((species.eq.2).and.(in%boole_static_ne)) cycle
            output%prism_moments(1,:,species) = output%prism_moments(1,:,species) * ep%exit_time_correction
        enddo
        if (boole_ion_layer) output%prism_moments(1,:,1) = output%prism_moments(1,:,1) + refill_prism
        !Ghost layer of the random-walk species: reservoir inflow fitted to the target at the wall (after the correction)
        if (in%rw_ghost_layer_width.gt.0.0_dp) then
            do species = 1,2
                if (.not.in%boole_honest_tracing(species)) call apply_rw_ghost_layer(species)
            enddo
        endif

        call perform_electric_potential_update(i)

        mismatch = calc_quasineutrality_mismatch()
        one_d%mismatch = mismatch
        print*, 'quasineutrality mismatch sum|n_e-n_i|V / sum(n_e+n_i)V = ', mismatch, ', noise level = ', one_d%mismatch_noise
        boole_converged = boole_allow_early_exit .and. &
            (((in%quasineutrality_tol.gt.0.0_dp) .and. (mismatch.le.in%quasineutrality_tol)) .or. &
             ((in%noise_tolerance_factor.gt.0.0_dp) .and. (mismatch.le.in%noise_tolerance_factor*one_d%mismatch_noise)))
        boole_last_update = boole_converged .or. (i.eq.max(in%n_electric_potential_updates,1))
        if ((.not.in%reduced_output) .or. boole_last_update) call print_data(i, source_step)
        if (boole_converged) then
            print*, 'source step ', source_step, ': quasineutral after electric potential update ', i, ', moving on'
            exit
        endif
    enddo

end subroutine run_scef_iterations

subroutine write_response_matrices(source_step, i)

    !response_matrix_species<k>_<source_step>_<i>.dat: row = shell, column = birth shell; entry = density [cm^-3] in the
    !shell produced by the markers born in the birth shell, sum(weight*time)/(V_shell*time_step*num_particles), i.e.
    !absolute, before the exit-time correction and without the ghost-layer reservoir or Krook refill. Summed over the
    !columns it is the uncorrected shell density of the species. The source of this step is particle_source_<source_step>.dat.

    use gorilla_applets_types_mod, only: in, g, one_d
    use tetra_grid_settings_mod, only: grid_size

    integer, intent(in) :: source_step, i
    integer :: species, ns, unit
    character(len=128) :: filename

    do species = 1,2
        write(filename,'(a,i0,a,i0,a,i0,a)') 'response_matrix_species', species, '_', source_step, '_', i, '.dat'
        open(newunit=unit, file=trim(filename), status='replace')
        write(unit,'(a)') '# row: shell, column: birth shell; density [cm^-3] from the markers born in that shell'
        do ns = 1, grid_size(1)
            write(unit,'(1000es16.7)') one_d%response(ns,:,species)/(g%s_shell_volumes(ns)*in%time_step*in%num_particles)
        enddo
        close(unit)
    enddo

end subroutine write_response_matrices

function ghost_wall_s() result(s_wall)

    !s of the ghost-layer wall: the vertex nearest s = (1 - rw_ghost_layer_width)^2, as in calc_density_via_random_walk

    use gorilla_applets_types_mod, only: in, g
    use tetra_grid_settings_mod, only: grid_size

    real(dp) :: s_wall
    integer :: k_wall

    k_wall = minloc(abs(g%s_vertices - (1.0_dp - in%rw_ghost_layer_width)**2), 1)
    k_wall = min(max(k_wall, 3), grid_size(1))
    s_wall = g%s_vertices(k_wall)

end function ghost_wall_s

subroutine push_ion_refill_markers(i, s_wall, refill_prism)

    !Refill of the soft (Krook) ion layer s > s_wall. The layer removes honestly traced ions at the rate nu_K(s)
    !(krook_rate, see set_ion_krook_layer); in steady state it holds the target density if it is refilled at
    !nu_K(s)*n_target(s). The refill ions are in%num_particles extra markers born uniformly in s on [s_wall, 1] (and
    !in theta, phi), with pitch and energy as the source markers (Maxwellian at the local target T_i, Phi not in f).
    !Their physical density start%density = nu_K*n_target*in%time_step*(1-s_wall)/(1-sfc_s_min): the factor
    !in%time_step makes the moments normalised by in%time_step absolute densities (rate times residence time, like
    !the reservoir of the random-walk ghost layer, so they are not scaled by the exit-time correction), the last
    !factor corrects the position pdf of start%dist_position (uniform on [sfc_s_min, 1]) to the layer. They are
    !removed like all ions (Krook budget, s = 1, tracing time limit). The ion marker state of the source pass
    !(start, weights, exit data, moments and marker sums of species 1) is saved before and restored afterwards.

    use gorilla_applets_types_mod, only: in, start, weights, exit_data, output, one_d, g, moment_specs, &
                                         start_t, weights_t, exit_data_t
    use tetra_grid_settings_mod, only: grid_size, sfc_s_min, n_field_periods
    use constants, only: pi
    use scef_target_profiles_mod, only: target_density, rad_from_s
    use utils_data_pre_and_post_processing_mod, only: prepare_next_round_of_parallelised_particle_pushing, &
        calc_collision_coefficients_for_all_tetrahedra, normalise_prism_moments_and_prism_moments_squared
    use utils_scef_particle_init_mod, only: set_rest_of_individual_particle_specifications
    use utils_scef_particle_pushing_mod, only: parallelised_particle_pushing, set_ion_krook_layer, krook_rate

    integer, intent(in) :: i
    real(dp), intent(in) :: s_wall
    complex(dp), dimension(:), allocatable, intent(out) :: refill_prism

    type(start_t) :: start_sv
    type(weights_t) :: weights_sv
    type(exit_data_t) :: exit_data_sv
    complex(dp), dimension(:,:), allocatable :: tetr_sv, prism_sv, prism_sq_sv
    real(dp), dimension(:), allocatable :: msum_sv, msum_sq_sv, shell_refill, shell_target
    real(dp), dimension(:,:,:), allocatable :: rand_matrix
    real(dp) :: s_n, vol
    integer :: n, ns, k_b, n_at_limit

    start_sv = start
    weights_sv = weights
    exit_data_sv = exit_data
    tetr_sv = output%tetr_moments(:,:,1)
    prism_sv = output%prism_moments(:,:,1)
    if (moment_specs%boole_squared_moments) prism_sq_sv = output%prism_moments_squared(:,:,1)
    msum_sv = one_d%marker_sum(:,1)
    msum_sq_sv = one_d%marker_sum_sq(:,1)

    allocate(rand_matrix(5,in%num_particles,1))
    call random_number(rand_matrix)
    start%x(1,:,1) = s_wall + rand_matrix(1,:,1)*(1.0_dp - s_wall)
    start%x(2,:,1) = 2.0_dp*pi*rand_matrix(2,:,1)
    start%x(3,:,1) = 2.0_dp*pi/n_field_periods*rand_matrix(3,:,1)
    call set_rest_of_individual_particle_specifications(rand_matrix, species_in=(/1/))
    call set_ion_krook_layer(s_wall, in%ion_krook_rate)
    do n = 1, in%num_particles
        s_n = start%x(1,n,1)
        start%density(n,1) = krook_rate(s_n)*target_density(rad_from_s(s_n))*in%time_step &
                             *(1.0_dp - s_wall)/(1.0_dp - sfc_s_min)
    enddo

    call prepare_next_round_of_parallelised_particle_pushing(1)
    if (in%boole_collisions) call calc_collision_coefficients_for_all_tetrahedra(1)
    call parallelised_particle_pushing(1, i, boole_diffusion_coefficient=.false.)
    call set_ion_krook_layer(1.0_dp, 0.0_dp)
    call normalise_prism_moments_and_prism_moments_squared(1, time_in=in%time_step)
    refill_prism = output%prism_moments(1,:,1)

    n_at_limit = count(exit_data%t_confined(:,1).ge.(1.0_dp - 1.0d-10)*start%t(1))
    print*, 'ion Krook layer refill: wall at s = ', s_wall, ', ', in%num_particles, ' refill markers, mean residence ', &
            sum(exit_data%t_confined(:,1))/in%num_particles, ' s, ', n_at_limit, ' at the tracing time limit'
    allocate(shell_refill(grid_size(1)), shell_target(grid_size(1)))
    do ns = 1, grid_size(1)
        vol = sum(output%prism_volumes(g%prisms_per_flux_tube(ns,:)))
        shell_refill(ns) = sum(real(refill_prism(g%prisms_per_flux_tube(ns,:)))*output%prism_volumes(g%prisms_per_flux_tube(ns,:)))/vol
        shell_target(ns) = 0.5_dp*(target_density(rad_from_s(g%s_vertices(ns))) + target_density(rad_from_s(g%s_vertices(ns+1))))
    enddo
    k_b = count(g%s_vertices(2:grid_size(1)+1).le.s_wall + 1.0d-12)   !shells inside the wall
    print*, 'ion Krook layer refill: density / target per shell inside the wall: ', shell_refill(1:k_b)/shell_target(1:k_b)
    print*, 'ion Krook layer refill: density / target per shell in the layer: ', &
            shell_refill(k_b+1:grid_size(1))/shell_target(k_b+1:grid_size(1))

    start = start_sv
    weights = weights_sv
    exit_data = exit_data_sv
    output%tetr_moments(:,:,1) = tetr_sv
    output%prism_moments(:,:,1) = prism_sv
    if (moment_specs%boole_squared_moments) output%prism_moments_squared(:,:,1) = prism_sq_sv
    one_d%marker_sum(:,1) = msum_sv
    one_d%marker_sum_sq(:,1) = msum_sq_sv

end subroutine push_ion_refill_markers

subroutine save_calibration_files(species, source_step, i)

    !Keep a copy of the calibration output of every recalibration: A_and_B_species<k>_<source_step>_<i>.dat
    !and calibration_quality_species<k>_<source_step>_<i>.dat (the plain names are overwritten each time).

    integer, intent(in) :: species, source_step, i
    character(len=64) :: suffix
    character(len=256) :: base(2)
    integer :: j
    logical :: exists

    write(suffix,'(i0,a,i0,a,i0,a)') species, '_', source_step, '_', i, '.dat'
    base(1) = 'A_and_B_species'
    base(2) = 'calibration_quality_species'
    do j = 1, 2
        inquire(file=trim(base(j))//char(48+species)//'.dat', exist=exists)
        if (exists) call execute_command_line('cp '//trim(base(j))//char(48+species)//'.dat '// &
                                              trim(base(j))//trim(suffix))
    enddo

end subroutine save_calibration_files

end module self_consistent_electric_field_mod