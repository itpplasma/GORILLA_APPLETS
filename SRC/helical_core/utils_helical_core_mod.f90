module utils_helical_core_mod
!
! Module for helical core particle tracing utilities.
!
! This is a simplified version of utils_anomalous_transport_mod that:
!   - Provides particle pushing without anomalous displacement
!   - Does NOT include straight-line displacement routines
!   - Does NOT include electric potential perturbation scan routines
!   - Does NOT include diffusion coefficient calculation routines
!
! Contains routines for:
!   - Reading helical core input parameters
!   - Parallelised particle pushing (without anomalous displacement)
!   - Orbit timestep integration (standard guiding-center)
!

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    !per-marker diagnostic (delta-f weight analysis): birth point, birth weight and the marker's summed
    !contribution sum(w*int vpar dt) to the parallel-flow moment, written to marker_weights.dat
    logical, public :: boole_marker_weights_output = .false.
    real(dp), dimension(:,:), allocatable, public :: marker_diag

    !time-dependent delta-f weights (Wang et al. 1999, Eqs. 51-52 without marker injection):
    !markers loaded from the local Maxwellian F0 (g = F0 up to a constant), weights start at 0 and collect the
    !source -v_d.grad(F0)/F0 at every tetrahedron crossing at the current position,
    !    dw/dt = (1 - w1) sigma,   dw1/dt = (1 - w1) sigma   (w1: marker density g = F0/(1 - w1)),
    !and moments are averaged over [delta_f_burn_in_time, time_step]. Without restoring terms w1 = w.
    logical, public :: boole_df_time_dependent = .false.
    logical, public :: boole_df_second_weight = .false.
    !source integrated exactly per crossing: int sigma dt = -[ln F0(exit) - ln F0(entry)] with F0 = n T^(-3/2) exp(-E/T)
    !from the vertex-data source profiles n_src, T_src (tapered flux functions, continuous across faces -> telescopes on
    !closed orbits; needs vertex data with n_src, T_i_src, T_e_src from profile_gradients.py)
    logical, public :: boole_df_exact_source = .true.
    !restoring with species-resolved kicks: only the like-species part of the test-particle kicks is restored
    !(collisions_split_by_species); the unlike part (e-i friction for electron markers) stays. Required for
    !electrons (e-i is the leading momentum exchange), optional for ions (i-e part O(sqrt(me/mi))).
    logical, public :: boole_df_split_species = .false.
    !inductive parallel electric field drive of time-dependent delta-f (orbits unchanged, source only):
    !    dw/dt += (1 - w1) q E_par v_par / T,   E_par = df_v_loop/(2 pi R) B_phi/B + df_e_par_scale * E_par(vertex data)
    !(-dE/dt dF0/dE with dE/dt = q E_par v_par). Not added to w1: E_par does not move the markers, so g/F0 is unchanged.
    !Without the gradient source (boole_df_gradient_source = .false.) only the E_par response is computed; w1 still
    !follows -d ln F0 so that (1 - w1) = F0/g stays right.
    real(dp), public :: df_v_loop = 0.0_dp          ![statV]
    real(dp), public :: df_e_par_scale = 0.0_dp
    logical, public :: boole_df_gradient_source = .true.
    !ion-flow drag on electron markers (linearised e-i collisions with an ion background moving at u_i,par):
    !    dw/dt += (1 - w1) nu_D^ei(v) m_e v_par u_i,par / T_e   (C_ei,u[F0]/F0, Lorentz part; markers still collide
    !with ions at rest, the O(u_i delta-f) correction is second order). nu_D^ei = 2 dhh(ion species) v0 from coleff,
    !summed over the ion background species; u_i,par = df_u_ipar_scale * u_ipar (vertex data). Physics weight only.
    real(dp), public :: df_u_ipar_scale = 0.0_dp
    real(dp), public :: df_burn_in_time = 0.0_dp
    real(dp), public :: df_time_offset = 0.0_dp          !global time at the start of the current slice
    real(dp), dimension(:), allocatable, public :: w_td, w1_td

contains

subroutine read_helical_core_inp_into_type

    use gorilla_applets_types_mod, only: in
    use delta_f_restoring_mod, only: boole_restoring, n_rest_psi, n_rest_theta, rest_min_markers, rest_max_condition

    real(dp) :: time_step, energy_eV, n_particles, density
    logical :: boole_squared_moments, boole_point_source, boole_collisions, boole_precalc_collisions, boole_refined_sqrt_g, &
               boole_monoenergetic, boole_linear_density_simulation, boole_antithetic_variate, &
               boole_linear_temperature_simulation, boole_write_vertex_indices, boole_write_vertex_coordinates, &
               boole_write_prism_volumes, boole_write_refined_prism_volumes, boole_write_moments, boole_write_fourier_moments, &
               boole_write_exit_data, boole_write_grid_data, boole_preserve_energy_and_momentum_during_collisions, &
               boole_eliminate_particles_outside_flux, boole_delta_f, boole_unidirectional_beam
    logical :: boole_profiles_from_vertex_data = .false.
    logical :: boole_write_marker_weights = .false.
    logical :: boole_load_local_maxwellian = .false.
    logical :: boole_delta_f_time_dependent = .false.
    logical :: boole_delta_f_second_weight = .false.
    logical :: boole_delta_f_exact_source = .true.
    real(dp) :: delta_f_burn_in_time = 0.0_dp
    logical :: boole_delta_f_restoring = .false.
    logical :: boole_delta_f_restoring_like_species_only = .false.
    real(dp) :: delta_f_loop_voltage = 0.0_dp      ![V]
    real(dp) :: delta_f_e_par_scale = 0.0_dp
    logical :: boole_delta_f_gradient_source = .true.
    real(dp) :: delta_f_ion_flow_scale = 0.0_dp
    integer :: n_restoring_psi_bins = 30, n_restoring_theta_bins = 16, restoring_min_markers = 50
    real(dp) :: restoring_max_condition = 1.0d8
    real(dp) :: marker_loading_psi_max = 1.0d10
    integer :: i_integrator_type, seed_option, n_species, n_time_slices !i_integrator_type, seed_option: read for compatibility with existing input files, unused
    real(dp) :: flux_threshold_for_elimination, beam_density_fraction, reservoir_min_volume_fraction, &
                background_temperature_eV, reservoir_capacity_flow, reservoir_capacity_temperature

    integer :: s_inp_unit

    NAMELIST /helical_core_nml/ time_step, energy_eV, n_particles, boole_squared_moments, boole_point_source, &
    & boole_collisions, boole_precalc_collisions, density, boole_refined_sqrt_g, boole_monoenergetic, &
    & boole_linear_density_simulation, boole_antithetic_variate, boole_linear_temperature_simulation, i_integrator_type, &
    & seed_option, boole_write_vertex_indices, boole_write_vertex_coordinates, boole_write_prism_volumes, &
    & boole_write_refined_prism_volumes, boole_write_moments, boole_write_fourier_moments, boole_write_exit_data, &
    & boole_write_grid_data, boole_preserve_energy_and_momentum_during_collisions, n_species, &
    & boole_eliminate_particles_outside_flux, flux_threshold_for_elimination, boole_delta_f, &
    & n_time_slices, boole_unidirectional_beam, beam_density_fraction, reservoir_min_volume_fraction, &
    & background_temperature_eV, reservoir_capacity_flow, reservoir_capacity_temperature, &
    & boole_profiles_from_vertex_data, boole_write_marker_weights, boole_load_local_maxwellian, &
    & boole_delta_f_time_dependent, boole_delta_f_second_weight, delta_f_burn_in_time, boole_delta_f_exact_source, &
    & boole_delta_f_restoring, n_restoring_psi_bins, n_restoring_theta_bins, restoring_min_markers, &
    & restoring_max_condition, marker_loading_psi_max, boole_delta_f_restoring_like_species_only, &
    & delta_f_loop_voltage, delta_f_e_par_scale, boole_delta_f_gradient_source, delta_f_ion_flow_scale

    !optional keys keep their input_t defaults when absent from the file
    n_time_slices = in%n_time_slices
    boole_unidirectional_beam = in%boole_unidirectional_beam
    beam_density_fraction = in%beam_density_fraction
    reservoir_min_volume_fraction = in%reservoir_min_volume_fraction
    background_temperature_eV = in%background_temperature_eV
    reservoir_capacity_flow = in%reservoir_capacity_flow
    reservoir_capacity_temperature = in%reservoir_capacity_temperature

    boole_precalc_collisions = .false. !obsolete key, still accepted in input files
    open(newunit = s_inp_unit, file='helical_core.inp', status='unknown')
    read(s_inp_unit,nml=helical_core_nml)
    close(s_inp_unit)

    in%time_step = time_step
    in%energy_eV = energy_eV
    in%n_particles = n_particles
    in%density = density
    in%boole_squared_moments = boole_squared_moments
    in%boole_point_source = boole_point_source
    in%boole_collisions = boole_collisions
    if (boole_precalc_collisions) print*, 'Note: boole_precalc_collisions is obsolete and ignored; ' // &
        'collisions use one random stream per marker (initialise_seed_for_marker)'
    in%boole_refined_sqrt_g = boole_refined_sqrt_g
    in%boole_monoenergetic = boole_monoenergetic
    in%boole_linear_density_simulation = boole_linear_density_simulation
    in%boole_antithetic_variate = boole_antithetic_variate
    in%boole_linear_temperature_simulation = boole_linear_temperature_simulation
    in%num_particles = int(n_particles)
    in%boole_write_vertex_indices = boole_write_vertex_indices
    in%boole_write_vertex_coordinates = boole_write_vertex_coordinates
    in%boole_write_prism_volumes = boole_write_prism_volumes
    in%boole_write_refined_prism_volumes = boole_write_refined_prism_volumes
    in%boole_write_moments = boole_write_moments
    in%boole_write_fourier_moments = boole_write_fourier_moments
    in%boole_write_exit_data = boole_write_exit_data
    in%boole_write_grid_data = boole_write_grid_data
    in%boole_preserve_energy_and_momentum_during_collisions = boole_preserve_energy_and_momentum_during_collisions
    in%n_species = n_species
    in%boole_eliminate_particles_outside_flux = boole_eliminate_particles_outside_flux
    in%flux_threshold_for_elimination = flux_threshold_for_elimination
    in%boole_delta_f = boole_delta_f
    in%boole_profiles_from_vertex_data = boole_profiles_from_vertex_data
    in%boole_load_local_maxwellian = boole_load_local_maxwellian
    in%marker_loading_psi_max = marker_loading_psi_max
    if ((marker_loading_psi_max.lt.1.0_dp).and..not.boole_load_local_maxwellian) then
        print*, 'Error: marker_loading_psi_max < 1 requires boole_load_local_maxwellian'
        stop
    endif
    boole_marker_weights_output = boole_write_marker_weights
    in%n_time_slices = n_time_slices
    in%boole_unidirectional_beam = boole_unidirectional_beam
    in%beam_density_fraction = beam_density_fraction
    in%reservoir_min_volume_fraction = reservoir_min_volume_fraction
    in%background_temperature_eV = background_temperature_eV
    in%reservoir_capacity_flow = reservoir_capacity_flow
    in%reservoir_capacity_temperature = reservoir_capacity_temperature
    boole_df_time_dependent = boole_delta_f_time_dependent
    boole_df_second_weight = boole_delta_f_second_weight
    boole_df_exact_source = boole_delta_f_exact_source .and. boole_profiles_from_vertex_data
    df_burn_in_time = delta_f_burn_in_time
    boole_restoring = boole_delta_f_restoring
    boole_df_split_species = boole_delta_f_restoring_like_species_only .and. boole_delta_f_restoring
    df_v_loop = delta_f_loop_voltage*1.0d8/2.99792458d10   !V -> statV
    df_e_par_scale = delta_f_e_par_scale
    boole_df_gradient_source = boole_delta_f_gradient_source
    df_u_ipar_scale = delta_f_ion_flow_scale
    if (((df_v_loop.ne.0.0_dp).or.(df_e_par_scale.ne.0.0_dp).or.(df_u_ipar_scale.ne.0.0_dp).or. &
         .not.boole_df_gradient_source).and. &
        .not.boole_delta_f_time_dependent) then
        print*, 'Error: delta_f_loop_voltage, delta_f_e_par_scale, delta_f_ion_flow_scale and ', &
                'boole_delta_f_gradient_source = .false. ', &
                'need boole_delta_f_time_dependent'
        stop
    endif
    n_rest_psi = n_restoring_psi_bins
    n_rest_theta = n_restoring_theta_bins
    rest_min_markers = restoring_min_markers
    rest_max_condition = restoring_max_condition
    if (boole_restoring.and..not.(boole_delta_f_time_dependent.and.boole_collisions)) then
        print*, 'Error: boole_delta_f_restoring requires boole_delta_f_time_dependent and boole_collisions'
        stop
    endif
    if (boole_restoring.and.boole_preserve_energy_and_momentum_during_collisions) then
        print*, 'Error: boole_delta_f_restoring replaces the reservoir of the conserving full-f collisions; ', &
                'set boole_preserve_energy_and_momentum_during_collisions = .false.'
        stop
    endif
    if (boole_df_time_dependent) then
        if (.not.boole_delta_f) then
            print*, 'Error: boole_delta_f_time_dependent requires boole_delta_f'
            stop
        endif
        if (.not.(boole_load_local_maxwellian.and.boole_profiles_from_vertex_data)) then
            print*, 'Error: boole_delta_f_time_dependent needs markers loaded from the local Maxwellian ', &
                    '(boole_load_local_maxwellian and boole_profiles_from_vertex_data), so that g = F0'
            stop
        endif
        if ((delta_f_burn_in_time.lt.0.0_dp).or.(delta_f_burn_in_time.ge.time_step)) then
            print*, 'Error: delta_f_burn_in_time must lie in [0, time_step)'
            stop
        endif
    endif

    ! Set defaults for anomalous transport-specific parameters (disabled)
    in%boole_calc_diffusion_coefficient = .false.
    in%i_scan_option = 0
    in%anomalous_diffusion_coefficient = 0.0_dp

    print *,'GORILLA_APPLETS: Loaded input data from helical_core.inp'

end subroutine read_helical_core_inp_into_type

! ====================================================================
subroutine parallelised_particle_pushing_helical_core(species, n_particles_in, boole_reuse_weights_in, i_slice_in)
!
! Parallelised particle pushing for helical core.
! Standard guiding-center orbit integration without anomalous displacement.
! Markers continue from start (update_start_type), so repeated calls push them in time slices;
! boole_reuse_weights_in keeps the weights of the previous slice instead of recomputing them, and
! i_slice_in gives every slice its own random number streams (the same streams in every slice would
! replay the same collision noise for each marker and heat the markers).
!
    use gorilla_applets_types_mod, only: counter, c, in, time_t, moment_specs, counter_t, particle_status_t, start, s, weights
    use tetra_grid_mod, only: ntetr
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    use utils_parallelised_particle_pushing_mod, only: print_progress, handle_lost_particles, add_marker_moments_to_thread_sums, &
        add_thread_moments_to_output, &
        add_local_counter_to_counter, initialise_loop_variables, carry_out_collisions, update_exit_data, update_start_type, &
        initialise_seed_for_marker, collisions_split_by_species
    use utils_orbit_timestep_mod, only: start_touched_tetr_tracking, stop_touched_tetr_tracking
    use delta_f_restoring_mod, only: boole_restoring, n_rest_bins, rest_loss, marker_tetr, add_kick_to_losses, &
        given_thr, rest_given

    integer, intent(in)                               :: species
    integer, intent(in), optional                     :: n_particles_in
    logical, intent(in), optional                     :: boole_reuse_weights_in
    logical                                           :: boole_reuse_weights
    integer, intent(in), optional                     :: i_slice_in
    integer                                           :: i_slice
    integer                                           :: kpart, iantithetic, ind_tetr, iface, n_particles
    integer                                           :: p, l, n, i
    real(dp), dimension(3)                            :: x
    real(dp)                                          :: vpar, vperp, t_tot
    type(time_t)                                      :: t
    type(counter_t)                                   :: local_counter
    type(particle_status_t)                           :: particle_status
    complex(dp), dimension(:,:), allocatable          :: local_tetr_moments, thread_tetr_moments, thread_prism_moments_squared
    real(dp), dimension(:,:), allocatable             :: thread_loss   !momentum/energy lost by delta-f per bin
    real(dp)                                          :: vpar_kick, vperp_kick
    real(dp), dimension(4)                            :: kick_like
    integer                                           :: j_like

    if (present(n_particles_in)) then
        n_particles = n_particles_in
    else
        n_particles = in%num_particles
    endif
    boole_reuse_weights = .false.
    if (present(boole_reuse_weights_in)) boole_reuse_weights = boole_reuse_weights_in
    i_slice = 1
    if (present(i_slice_in)) i_slice = i_slice_in

    allocate(local_tetr_moments(moment_specs%n_moments,ntetr))
    !marker_diag holds birth values and sums over all time slices: (re)set only in the first slice
    if (boole_marker_weights_output.and.(i_slice.eq.1)) then
        if (allocated(marker_diag)) deallocate(marker_diag)
        allocate(marker_diag(12, n_particles))
        marker_diag = 0.0_dp
        marker_diag(9, :) = -1.0_dp   !loss time: -1 = not lost
    endif
    kpart = 0
    iantithetic = 1
    if (in%boole_antithetic_variate) iantithetic = 2

    t_tot = 0.0_dp

    !like-species background: the ion (species 1) for ion markers, the electrons (last species c%n) for electrons
    j_like = merge(1, c%n, start%particle_charge(species) > 0.0_dp)
    if ((df_u_ipar_scale.ne.0.0_dp).and.((start%particle_charge(species) > 0.0_dp).or..not.in%boole_collisions)) then
        print*, 'Error: delta_f_ion_flow_scale is the drag on electron markers and needs boole_collisions'
        stop
    endif
    if (boole_restoring.and.(start%particle_charge(species) < 0.0_dp).and..not.boole_df_split_species) then
        print*, 'Error: delta-f restoring for electron markers needs boole_delta_f_restoring_like_species_only', &
                ' (otherwise the e-i friction would be restored)'
        stop
    endif

    !$OMP PARALLEL DEFAULT(NONE) &
    !$OMP& SHARED(counter, kpart, species, in, c, iantithetic, start, s, n_particles, boole_reuse_weights, i_slice, &
    !$OMP& moment_specs, ntetr, boole_restoring, n_rest_bins, rest_loss, marker_tetr, w_td, weights, rest_given, &
    !$OMP& boole_marker_weights_output, marker_diag, df_time_offset, j_like, boole_df_split_species) &
    !$OMP& REDUCTION(+:t_tot) &
    !$OMP& PRIVATE(p, l, n, i, x, vpar, vperp, t, ind_tetr, iface, local_tetr_moments, local_counter, particle_status, &
    !$OMP& thread_tetr_moments, thread_prism_moments_squared, thread_loss, vpar_kick, vperp_kick, kick_like)

    if (omp_get_thread_num().eq.0) print*, 'Number of threads: ', omp_get_num_threads()
    if (boole_restoring) then
        allocate(thread_loss(2, n_rest_bins))
        thread_loss = 0.0_dp
        given_thr = 0.0_dp
    endif

    !moments are summed per thread and added to the output once per thread
    allocate(thread_tetr_moments(moment_specs%n_moments,ntetr))
    allocate(thread_prism_moments_squared(moment_specs%n_moments, &
                                          merge(ntetr/3, 0, moment_specs%boole_squared_moments)))
    thread_tetr_moments = (0.0_dp, 0.0_dp)
    thread_prism_moments_squared = (0.0_dp, 0.0_dp)
    local_tetr_moments = (0.0_dp, 0.0_dp)
    call start_touched_tetr_tracking(ntetr)

    !$OMP DO SCHEDULE(static)
    do p = 1, n_particles/iantithetic

        do l = 1, iantithetic
            n = (p-1)*iantithetic + l
            call initialise_seed_for_marker(n, i_slice) !random stream of this marker and slice

            !$omp atomic update
            kpart = kpart + 1
            call print_progress(n_particles, kpart, n)

            ! Skip particles that were eliminated at initialization
            if (start%lost(n, species)) then
                call update_exit_data(.true., 0.0_dp, start%x(:,n,species), 0.0_dp, 0.0_dp, 0, n, species_in=species, ind_tetr=-1)
                cycle
            endif

            call initialise_loop_variables(l, n, local_counter, particle_status, t, local_tetr_moments, x, vpar, vperp, species)

            !zero time step only initialises the marker (tetrahedron and weight), so that the first collision
            !already uses the final particle weight
            t%step = 0.0_dp
            call orbit_timestep_helical_core(x, vpar, vperp, t, particle_status, ind_tetr, iface, n, &
                                          local_tetr_moments, local_counter, species, start%t(species), boole_reuse_weights)
            t%step = start%t(species)

            i = 0

            do while (t%confined.lt.start%t(species))
                i = i + 1

                ! Apply collisions if enabled
                if (in%boole_collisions.and.boole_df_split_species) then
                    !only the like-species kick is restored (W = base * w)
                    call collisions_split_by_species(i, t, x, vpar, vperp, ind_tetr, iface, species, j_like, kick_like)
                    call add_kick_to_losses(thread_loss, ind_tetr, &
                        real(weights%original(n, species), dp)*w_td(n), start%particle_mass(species), &
                        kick_like(1), kick_like(2), kick_like(3), kick_like(4))
                    t%step = t%step / start%v0(species)
                elseif (in%boole_collisions) then
                    vpar_kick = vpar
                    vperp_kick = vperp
                    call carry_out_collisions(i, n, t, x, vpar, vperp, ind_tetr, iface, species,iswmode_in=1)
                    !momentum and energy removed from delta-f by the test-particle kick (W = base * w)
                    if (boole_restoring) call add_kick_to_losses(thread_loss, ind_tetr, &
                        real(weights%original(n, species), dp)*w_td(n), start%particle_mass(species), &
                        vpar_kick, vperp_kick, vpar, vperp)
                    t%step = t%step / start%v0(species)
                else
                    t%step = start%t(species) - t%confined
                endif

                ! Perform guiding-center orbit integration (NO anomalous displacement)
                call orbit_timestep_helical_core(x, vpar, vperp, t, particle_status, ind_tetr, iface, n, &
                                              local_tetr_moments, local_counter, species, start%t(species), &
                                              boole_reuse_weights)

                t%confined = t%confined + t%step - t%remain
                t_tot = t_tot + t%step - t%remain

                if (ind_tetr.eq.-1) then
                    call handle_lost_particles(local_counter, particle_status%lost)
                    if (boole_marker_weights_output) then
                        !global loss time (all slices), last position, kind (1 = left the domain, 2 = pusher failure)
                        marker_diag(9, n) = df_time_offset + t%confined
                        marker_diag(10, n) = x(1)
                        marker_diag(11, n) = x(3)
                        marker_diag(12, n) = merge(2.0_dp, 1.0_dp, local_counter%pusher_failures.gt.0)
                    endif
                    exit
                endif
            enddo

            !$omp critical
            counter%integration_steps = counter%integration_steps + i
            call add_local_counter_to_counter(local_counter)
            !$omp end critical

            call update_exit_data(particle_status%lost, t%confined, x, vpar, vperp, i, n, species_in=species, ind_tetr=ind_tetr)
            call update_start_type(x, vpar, vperp, n, species, ind_tetr)
            if (boole_restoring) marker_tetr(n) = ind_tetr   !-1 if lost
        enddo

        call add_marker_moments_to_thread_sums(local_tetr_moments, thread_tetr_moments, thread_prism_moments_squared)
    enddo
    !$OMP END DO

    !$omp critical
    call add_thread_moments_to_output(thread_tetr_moments, thread_prism_moments_squared, species)
    if (boole_restoring) then
        rest_loss = rest_loss + thread_loss
        rest_given = rest_given + given_thr
    endif
    !$omp end critical
    if (allocated(thread_loss)) deallocate(thread_loss)
    call stop_touched_tetr_tracking
    !$OMP END PARALLEL

    print*, 'Total tracing time / number of particles: ', t_tot/n_particles, 's'

end subroutine parallelised_particle_pushing_helical_core

! ====================================================================
subroutine orbit_timestep_helical_core(x, vpar, vperp, t, particle_status, ind_tetr, iface, n, &
                                    local_tetr_moments, local_counter, species, t_tot, boole_reuse_weights)
!
! Standard orbit timestep for helical core.
! Performs guiding-center orbit integration without anomalous displacement.
!
    use tetra_physics_mod, only: tetra_physics
    use gorilla_settings_mod, only: optional_quantities_type
    use supporting_functions_mod, only: vperp_func
    use gorilla_applets_types_mod, only: counter_t, particle_status_t, start, in, time_t, weights
    use tetra_grid_settings_mod, only: grid_kind, sfc_s_min
    use utils_orbit_timestep_mod, only: initialize_constants_of_motion, compute_radial_fluxes, &
                                        update_local_tetr_moments, calc_particle_weights_and_jperp, &
                                        place_particle_on_grid, push_within_tetrahedron, push_across_axis_hole
    use utils_data_pre_and_post_processing_mod, only: normalised_poloidal_flux
    use delta_f_restoring_mod, only: boole_restoring, restoring_rate, given_thr

    real(dp), dimension(3), intent(inout)        :: x
    real(dp), intent(inout)                      :: vpar, vperp
    type(time_t), intent(inout)                  :: t
    type(particle_status_t), intent(inout)       :: particle_status
    integer, intent(inout)                       :: ind_tetr, iface
    integer, intent(in)                          :: n, species
    complex(dp), dimension(:,:), intent(inout)   :: local_tetr_moments
    type(counter_t), intent(inout)               :: local_counter
    real(dp), intent(in)                         :: t_tot
    logical, intent(in)                          :: boole_reuse_weights

    real(dp), dimension(3)                       :: z_save, z_entry
    real(dp)                                     :: t_pass, perpinv
    real(dp)                                     :: vpar_entry, vperp_entry, t_cross_start, dw, dw_rest, fac
    real(dp)                                     :: log_f0_entry, log_f0_exit, dw_e
    real(dp), dimension(3)                       :: x_entry
    logical                                      :: boole_t_finished, boole_pusher_failed, boole_lost_inside
    integer                                      :: ind_tetr_save, iper_phi
    type(optional_quantities_type)               :: optional_quantities

    if (.not.particle_status%initialized) then
        call place_particle_on_grid(x, vpar, vperp, ind_tetr, iface, z_save)
        if (ind_tetr.eq.-1) then
            t%remain = t%step
            return
        endif
        if (.not.boole_reuse_weights) then
            call calc_particle_weights_and_jperp(n, z_save, vpar, vperp, ind_tetr, species)
            if (in%boole_delta_f) then
                if (boole_df_time_dependent) then
                    !base weight (number of physical particles per marker, constant for markers loaded from F0);
                    !the delta-f weight starts at 0 and grows along the orbit
                    weights%original(n, species) = weights%w(n, species)
                    weights%w(n, species) = (0.0_dp, 0.0_dp)
                    w_td(n) = 0.0_dp
                    w1_td(n) = 0.0_dp
                else
                    call adapt_weights_delta_f(n, z_save, vpar, vperp, ind_tetr, species)
                    weights%original(n, species) = weights%w(n, species)
                endif
            endif
        endif
        if (boole_marker_weights_output.and.(.not.boole_reuse_weights)) then !birth values, first slice only
            marker_diag(1:3, n) = x
            marker_diag(4, n) = normalised_poloidal_flux(tetra_physics(ind_tetr)%Aphi1 + &
                                                         sum(tetra_physics(ind_tetr)%gAphi*z_save))
            marker_diag(5, n) = vpar
            marker_diag(6, n) = vperp
            marker_diag(7, n) = real(weights%w(n, species), dp)
        endif
        particle_status%initialized = .true.
    endif

    if (t%step.eq.0.0_dp) return
    if (particle_status%initialized) z_save = x - tetra_physics(ind_tetr)%x1
    call initialize_constants_of_motion(vperp, z_save, ind_tetr, perpinv)

    t%remain = t%step
    boole_t_finished = .false.
    local_counter%tetr_pushings = local_counter%tetr_pushings - 1

    do ! Loop for tetrahedron pushings until t%step is reached
        local_counter%tetr_pushings = local_counter%tetr_pushings + 1

        if (ind_tetr.eq.-1) then
            if ((grid_kind.eq.2).or.(grid_kind.eq.3)) then
                call push_across_axis_hole(x, vpar, vperp, z_save, perpinv, ind_tetr_save, ind_tetr, iface, &
                                           local_counter, boole_lost_inside)
                if (ind_tetr.eq.-1) exit   ! not in the hole (left at the outer boundary) or reflection failed: lost
            else
                exit
            endif
        endif

        ind_tetr_save = ind_tetr
        if (boole_df_time_dependent) then !entry point of this crossing, where the source rate is evaluated
            !local coordinates of THIS tetrahedron (as in the pusher's z_init); z_save still holds the exit point
            !in the previous tetrahedron's frame for every crossing after the first one of a time step
            z_entry = x - tetra_physics(ind_tetr)%x1
            x_entry = x
            vpar_entry = vpar
            vperp_entry = vperp
            t_cross_start = df_time_offset + t%confined + t%step - t%remain
        endif

        call push_within_tetrahedron(ind_tetr, iface, x, vpar, z_save, t%remain, t_pass, boole_t_finished, iper_phi, &
                                     optional_quantities, &
                                     boole_pusher_failed)
        if (boole_pusher_failed) then !particle removed by the pusher: lost, not re-injected
            local_counter%pusher_failures = local_counter%pusher_failures + 1
            exit
        endif

        vperp = vperp_func(z_save, perpinv, ind_tetr_save)

        t%remain = t%remain - t_pass

        if (boole_df_time_dependent) then
            !dw/dt = (1 - w1) sigma integrated over this crossing (exactly, or sigma at the entry point); the moments
            !of this crossing use the midpoint weight and are deposited only after the burn-in time
            !the restoring term (field-particle collisions) changes the physics weight w only, not the
            !marker-density weight w1 (Wang et al. 1999, Eqs. 51-52)
            fac = 1.0_dp
            if (boole_df_second_weight) fac = 1.0_dp - w1_td(n)
            if (boole_df_exact_source) then
                !exact: sigma = -d ln F0/dt along the orbit, F0 from the same continuous (barycentric) n, T at entry
                !(after the last collision kick) and exit; (1 - w1) evolves as F0/g with g constant along the orbit
                log_f0_entry = log_local_maxwellian(ind_tetr_save, x_entry(1), x_entry(3), vpar_entry, vperp_entry, &
                                                    species)
                log_f0_exit = log_local_maxwellian(ind_tetr_save, tetra_physics(ind_tetr_save)%x1(1) + z_save(1), &
                                                   tetra_physics(ind_tetr_save)%x1(3) + z_save(3), vpar, vperp, species)
                if (boole_df_second_weight) then
                    dw = fac * (1.0_dp - exp(log_f0_exit - log_f0_entry))
                else
                    dw = log_f0_entry - log_f0_exit
                endif
            else
                dw = fac * delta_f_source_rate(z_entry, vpar_entry, vperp_entry, ind_tetr_save, species) * t_pass
            endif
            !E_par drive (physics weight only); gradient source optionally off for w (w1 keeps it)
            dw_e = 0.0_dp
            if ((df_v_loop.ne.0.0_dp).or.(df_e_par_scale.ne.0.0_dp)) dw_e = fac * &
                e_par_source_rate(ind_tetr_save, x_entry(1), x_entry(3), 0.5_dp*(vpar_entry + vpar), species) * t_pass
            if (df_u_ipar_scale.ne.0.0_dp) dw_e = dw_e + fac * ion_flow_drag_rate(ind_tetr_save, x_entry(1), &
                x_entry(3), 0.5_dp*(vpar_entry + vpar), sqrt(vpar_entry**2 + vperp_entry**2), species) * t_pass
            dw_rest = 0.0_dp
            if (boole_restoring) dw_rest = fac * restoring_rate(ind_tetr_save, x_entry, vpar_entry, vperp_entry, &
                                                                species) * t_pass
            if (boole_df_second_weight) w1_td(n) = w1_td(n) + dw   !no marker injection
            if (.not.boole_df_gradient_source) dw = 0.0_dp
            dw = dw + dw_e
            if (t_cross_start.ge.df_burn_in_time) then
                weights%w(n, species) = weights%original(n, species) * (w_td(n) + 0.5_dp*(dw + dw_rest))
            else
                weights%w(n, species) = (0.0_dp, 0.0_dp)
            endif
            w_td(n) = w_td(n) + dw + dw_rest
            if (boole_restoring) given_thr = given_thr + real(weights%original(n, species), dp)*dw_rest* &
                [start%particle_mass(species)*vpar_entry, &
                 0.5_dp*start%particle_mass(species)*(vpar_entry**2 + vperp_entry**2)]
        elseif (in%boole_delta_f) then
            ! Apply smooth fading of particle weights for t > t_tot*2/3 (fixed-weight delta-f only)
            call apply_weight_fading(n, species, t, t_tot)
        endif

        call update_local_tetr_moments(local_tetr_moments, ind_tetr_save, n, optional_quantities, species)
        if (boole_marker_weights_output) marker_diag(8, n) = marker_diag(8, n) + &
                                        real(weights%w(n, species), dp)*optional_quantities%vpar_int
        if ((grid_kind.eq.2).or.(grid_kind.eq.3)) call compute_radial_fluxes(ind_tetr_save, ind_tetr, x)

        if (boole_t_finished) exit
    enddo

end subroutine orbit_timestep_helical_core

! ====================================================================
subroutine write_marker_weights
!
! Writes marker_weights.dat: marker index, birth R, phi, Z, psi_N, vpar, vperp, birth weight and the
! marker's summed contribution sum(w * int vpar dt) to the parallel-flow moment (not normalised), and the
! loss record: global loss time t_loss [s] (-1 if never lost), R_loss, Z_loss [cm] (last position) and
! loss_kind (1 = left the domain, 2 = pusher failure, 0 = not lost). Markers that were never placed have zeros.
!
    integer :: n, mw_unit

    if (.not.boole_marker_weights_output) return
    open(newunit = mw_unit, file = 'marker_weights.dat', status = 'replace')
    write(mw_unit, '(a)') '# n  R  phi  Z  psi_N  vpar  vperp  w_birth  sum_w_vpar_dt  t_loss  R_loss  Z_loss  loss_kind'
    do n = 1, size(marker_diag, 2)
        write(mw_unit, '(i10, 12es24.15)') n, marker_diag(:, n)
    enddo
    close(mw_unit)

end subroutine write_marker_weights

! ====================================================================
subroutine eliminate_particles_outside_flux_threshold
!
! Eliminates particles whose starting position has normalized poloidal flux
! greater than flux_threshold_for_elimination. Particles are marked as lost
! by setting start%lost to .true.
!
! The normalized poloidal flux is computed as:
!   s = (local_flux - flux_min) / (flux_max - flux_min)
! where s=0 at the magnetic axis and s=1 at the boundary.
!
    use gorilla_applets_types_mod, only: in, start
    use utils_data_pre_and_post_processing_mod, only: normalised_poloidal_flux
    use tetra_physics_mod, only: tetra_physics
    use find_tetra_mod, only: find_tetra

    integer  :: n, species, ind_tetr, iface, n_eliminated
    real(dp) :: vpar, vperp, local_flux, normalized_flux
    real(dp), dimension(3) :: x, z_local

    if (.not. in%boole_eliminate_particles_outside_flux) return

    n_eliminated = 0

    do species = 1, in%n_species
        do n = 1, in%num_particles
            if (start%lost(n, species)) cycle  ! Already marked as lost

            x = start%x(:, n, species)
            vpar = 0.0_dp
            vperp = 0.0_dp

            ! Find which tetrahedron this particle is in
            call find_tetra(x, vpar, vperp, ind_tetr, iface)

            if (ind_tetr == -1) then
                ! Particle is outside the grid - mark as lost
                start%lost(n, species) = .true.
                n_eliminated = n_eliminated + 1
                cycle
            endif

            ! Compute local poloidal flux
            z_local = x - tetra_physics(ind_tetr)%x1
            local_flux = tetra_physics(ind_tetr)%Aphi1 + sum(tetra_physics(ind_tetr)%gAphi * z_local)

            ! Compute normalized flux (0 at axis, 1 at boundary)
            normalized_flux = normalised_poloidal_flux(local_flux)

            ! Eliminate particle if flux exceeds threshold
            if (normalized_flux > in%flux_threshold_for_elimination) then
                start%lost(n, species) = .true.
                n_eliminated = n_eliminated + 1
            endif
        enddo
    enddo

    print *, 'Eliminated ', n_eliminated, ' particles with normalized flux > ', in%flux_threshold_for_elimination

end subroutine eliminate_particles_outside_flux_threshold

! ====================================================================
subroutine calc_v_r(z_save, vpar, vperp, ind_tetr, v_r, v_psi)
!
! Computes the contravariant velocity component in the radial direction (v^r).
!
! The guiding-center velocity is computed from the polynomial pusher's
! first-order coefficient (dz/dtau = b + A*z), then converted to physical
! time and projected onto the gradient of s.
!
! Input:
!   z_save   - local position within tetrahedron (x - x1)
!   vpar     - parallel velocity
!   vperp    - perpendicular velocity
!   ind_tetr - tetrahedron index
!
! Output:
!   v_r      - contravariant velocity component in radial direction
!
    use gorilla_applets_types_mod, only: flux
    use tetra_physics_mod, only: tetra_physics, cm_over_e
    use constants, only: clight

    real(dp), dimension(3), intent(in) :: z_save
    real(dp), intent(in) :: vpar, vperp
    integer, intent(in) :: ind_tetr
    real(dp), intent(out) :: v_r
    real(dp), intent(out), optional :: v_psi   !d A_phi/dt along the guiding-center orbit [G cm^2/s]

    real(dp) :: perpinv, k1, k3, bmod, phi_elec, vperp2, vpar2
    real(dp), dimension(4) :: z4, b, amat_in_z
    real(dp), dimension(4,4) :: amat
    real(dp), dimension(3) :: v_gc_tau, grad_r
    real(dp) :: dt_dtau

    ! Compute B-field magnitude at particle position
    bmod = tetra_physics(ind_tetr)%bmod1 + sum(tetra_physics(ind_tetr)%gb * z_save)

    ! Compute electric potential at particle position
    phi_elec = tetra_physics(ind_tetr)%Phi1 + sum(tetra_physics(ind_tetr)%gPhi * z_save)

    ! Compute perpendicular invariant (negative by GORILLA convention)
    perpinv = -0.5_dp * vperp**2 / bmod

    ! Compute auxiliary quantities (matching pusher_tetra_poly convention)
    vperp2 = vperp**2
    vpar2 = vpar**2
    k1 = vperp2 + vpar2 + 2.0_dp * perpinv * tetra_physics(ind_tetr)%bmod1
    k3 = tetra_physics(ind_tetr)%Phi1 - phi_elec

    ! Build the 4-vector z = (z_save, vpar)
    z4(1:3) = z_save
    z4(4) = vpar

    ! Compute ODE coefficients b (inhomogeneous term)
    b(1:3) = (tetra_physics(ind_tetr)%curlh * k1 &
            + perpinv * tetra_physics(ind_tetr)%gBxh1) * cm_over_e &
            - clight * (2.0_dp * k3 * tetra_physics(ind_tetr)%curlh &
            + tetra_physics(ind_tetr)%gPhixh1)
    b(4) = perpinv * tetra_physics(ind_tetr)%gBxcurlA - clight / cm_over_e * tetra_physics(ind_tetr)%gPhixcurlA

    ! Compute ODE matrix A
    amat = 0.0_dp
    amat(1:3,1:3) = perpinv * cm_over_e * tetra_physics(ind_tetr)%alpmat &
                  - clight * tetra_physics(ind_tetr)%betmat
    amat(4,4) = perpinv * cm_over_e * tetra_physics(ind_tetr)%spalpmat &
              - clight * tetra_physics(ind_tetr)%spbetmat
    amat(1:3,4) = tetra_physics(ind_tetr)%curlA

    ! Compute A*z
    amat_in_z = matmul(amat, z4)

    ! Guiding-center velocity in tau: dz/dtau = b + A*z (first-order coefficient)
    v_gc_tau = b(1:3) + amat_in_z(1:3)

    ! Convert from tau to Hamiltonian time: v_gc = v_gc_tau / dt_dtau
    dt_dtau = tetra_physics(ind_tetr)%dt_dtau_const

    ! Compute gradient of r from gradient of A_phi normalized by poloidal flux at boundary
    grad_r = tetra_physics(ind_tetr)%gAphi / (flux%poloidal_max - flux%poloidal_min)

    ! Compute contravariant velocity component v^r = v_gc . grad_r
    v_r = sum(v_gc_tau * grad_r) / dt_dtau
    if (present(v_psi)) v_psi = sum(v_gc_tau * tetra_physics(ind_tetr)%gAphi) / dt_dtau

end subroutine calc_v_r

! ====================================================================
subroutine adapt_weights_delta_f(n, z_save, vpar, vperp, ind_tetr, species)
!
! Sets particle weights for the delta-f method with weights fixed at birth.
!
    use gorilla_applets_types_mod, only: weights

    integer, intent(in) :: n, ind_tetr, species
    real(dp), dimension(3), intent(in) :: z_save
    real(dp), intent(in) :: vpar, vperp

    !weights%w holds the f_M weight with the local n and T (calc_particle_weights_and_jperp);
    !the delta-f source is -v_d.grad(f_M) = f_M * delta_f_source_rate
    weights%w(n,species) = weights%w(n,species) * delta_f_source_rate(z_save, vpar, vperp, ind_tetr, species)

end subroutine adapt_weights_delta_f

! ====================================================================
function log_local_maxwellian(ind_tetr, r, z, vpar, vperp, species) result(log_f0)
!
! ln F0 up to a constant, F0 = n T^(-3/2) exp(-E/T), with the source profiles n_src, T_src (tapered flux
! functions from profile_gradients.py: source switched off in the edge) interpolated linearly (barycentric) on
! the 2D vertex-data triangle of tetrahedron ind_tetr at (r, z), and E the kinetic energy (Phi = 0).
!
    use gorilla_applets_types_mod, only: start
    use constants, only: ev2erg
    use vertex_data_mod, only: vertex_data_source_profiles

    integer, intent(in) :: ind_tetr, species
    real(dp), intent(in) :: r, z, vpar, vperp
    real(dp) :: log_f0
    real(dp) :: dens, temp_i, temp_e, temp, energy_eV

    call vertex_data_source_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
    if (start%particle_charge(species) > 0.0_dp) then
        temp = temp_i
    else
        temp = temp_e
    endif
    energy_eV = 0.5_dp*start%particle_mass(species)*(vpar**2 + vperp**2)/ev2erg
    log_f0 = log(dens) - 1.5_dp*log(temp) - energy_eV/temp

end function log_local_maxwellian

! ====================================================================
function e_par_source_rate(ind_tetr, r, z, vpar, species) result(sigma)
!
! E_par drive divided by F0 [1/s]: sigma = q E_par v_par / T, T of F0 (source profile if the exact source is
! used, else the local vertex-data temperature), E_par from vertex_data_e_par (loop voltage and/or file E_par).
!
    use gorilla_applets_types_mod, only: start
    use constants, only: ev2erg
    use vertex_data_mod, only: vertex_data_e_par, vertex_data_profiles, vertex_data_source_profiles

    integer, intent(in) :: ind_tetr, species
    real(dp), intent(in) :: r, z, vpar
    real(dp) :: sigma
    real(dp) :: e_par, dens, temp_i, temp_e, temp

    call vertex_data_e_par(ind_tetr, r, z, df_v_loop, df_e_par_scale, e_par)
    if (boole_df_exact_source) then
        call vertex_data_source_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
    else
        call vertex_data_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
    endif
    temp = merge(temp_i, temp_e, start%particle_charge(species) > 0.0_dp)
    sigma = start%particle_charge(species)*e_par*vpar/(temp*ev2erg)

end function e_par_source_rate

! ====================================================================
function ion_flow_drag_rate(ind_tetr, r, z, vpar, v, species) result(sigma)
!
! Ion-flow drag on electron markers divided by F0 [1/s]: sigma = nu_D^ei(v) m_e v_par u_i,par / T_e
! (linearised C_ei[F0] for ions shifted by u_i,par; F0 Maxwellian at rest). nu_D^ei = sum over the ion background
! species (all but the last, electrons) of 2 dhh v0 (coleff, tetrahedron coefficients, as in stost); T_e as in
! e_par_source_rate.
!
    use gorilla_applets_types_mod, only: start, c
    use constants, only: ev2erg
    use collis_ions, only: coleff, nu_scale_factor
    use vertex_data_mod, only: vertex_data_u_ipar, vertex_data_profiles, vertex_data_source_profiles

    integer, intent(in) :: ind_tetr, species
    real(dp), intent(in) :: r, z, vpar, v
    real(dp) :: sigma
    real(dp) :: u_ipar, dens, temp_i, temp_e, nu_d
    real(dp), dimension(c%n) :: dpp_vec, dhh_vec, fpeff_vec

    call vertex_data_u_ipar(ind_tetr, r, z, df_u_ipar_scale, u_ipar)
    if (boole_df_exact_source) then
        call vertex_data_source_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
    else
        call vertex_data_profiles(ind_tetr, r, z, dens, temp_i, temp_e)
    endif
    call coleff(c%efcolf_mat(:,ind_tetr), c%velrat_mat(:,ind_tetr), c%enrat_mat(:,ind_tetr), v/start%v0(species), &
                dpp_vec, dhh_vec, fpeff_vec)
    nu_d = 2.0_dp*sum(dhh_vec(1:c%n-1))*nu_scale_factor*start%v0(species)
    sigma = nu_d*start%particle_mass(species)*vpar*u_ipar/(temp_e*ev2erg)

end function ion_flow_drag_rate

! ====================================================================
function delta_f_source_rate(z_save, vpar, vperp, ind_tetr, species) result(sigma)
!
! Delta-f source divided by the local Maxwellian, sigma = -v_d.grad(f_M)/f_M [1/s], at the
! guiding-center position z_save (local coordinates of tetrahedron ind_tetr) and velocity (vpar, vperp).
!
    use gorilla_applets_types_mod, only: start, in
    use tetra_physics_mod, only: tetra_physics
    use constants, only: ev2erg
    use marker_distribution_mod, only: linear_profile_slope
    use vertex_data_mod, only: vertex_data_profiles

    real(dp), dimension(3), intent(in) :: z_save
    real(dp), intent(in) :: vpar, vperp
    integer, intent(in) :: ind_tetr, species
    real(dp) :: sigma

    real(dp) :: v_r, v_psi, r, z
    real(dp) :: dens, temp_i, temp_e, ddens, dtemp_i, dtemp_e, temp, dtemp, energy_eV

    if (in%boole_profiles_from_vertex_data) then
        !Local Maxwellian f_M(n(psi), T(psi), E) with psi = A_phi and Phi = 0 (E = kinetic energy):
        !-v^psi df_M/dpsi = -v^psi f_M [n'/n + (E/T - 3/2) T'/T].
        !TODO (Phi /= 0): use the total energy, i.e. add (e/T) dPhi/dpsi to the density term.
        call calc_v_r(z_save, vpar, vperp, ind_tetr, v_r, v_psi)
        r = tetra_physics(ind_tetr)%x1(1) + z_save(1)
        z = tetra_physics(ind_tetr)%x1(3) + z_save(3)
        call vertex_data_profiles(ind_tetr, r, z, dens, temp_i, temp_e, ddens, dtemp_i, dtemp_e)
        if (start%particle_charge(species) > 0.0_dp) then
            temp = temp_i
            dtemp = dtemp_i
        else
            temp = temp_e
            dtemp = dtemp_e
        endif
        energy_eV = 0.5_dp*start%particle_mass(species)*(vpar**2 + vperp**2)/ev2erg
        sigma = -v_psi * (ddens/dens + (energy_eV/temp - 1.5_dp)*dtemp/temp)
    else
        call calc_v_r(z_save, vpar, vperp, ind_tetr, v_r)
        !Densities follow the linear profile f = f_M*linear_profile_factor(r), so -v^r\partial f/\partial r turns into
        !-v^r*linear_profile_slope*f_M
        sigma = -v_r * linear_profile_slope
    endif

end function delta_f_source_rate

! ====================================================================
subroutine apply_weight_fading(n, species, t, t_tot)
!
! Applies smooth fading of particle weights for t > t_tot*(1-alpha).
! weights%w = weights%original * 0.5*(1 + cos(pi*(t - t_tot*(1-alpha))/(t_tot*alpha)))
! This smoothly fades from original weight at t=t_tot*(1-alpha) to 0 at t=t_tot.
!
    use gorilla_applets_types_mod, only: weights, time_t
    use constants, only: pi

    integer, intent(in)       :: n, species
    type(time_t), intent(in)  :: t
    real(dp), intent(in)      :: t_tot

    real(dp) :: t_current, fade_factor, t_fade_start
    real(dp) :: alpha = 1.0_dp / 3.0_dp  ! Fraction of tracing time over which fading occurs

    ! Compute current time after this push: t%confined + (t%step - t%remain)
    t_current = t%confined + t%step - t%remain
    t_fade_start = t_tot * (1.0_dp - alpha)

    if (t_current > t_fade_start) then
        fade_factor = 0.5_dp * (1.0_dp + cos(pi * (t_current - t_fade_start) / (t_tot * alpha)))
        weights%w(n, species) = weights%original(n, species) * fade_factor
    endif

end subroutine apply_weight_fading

! ====================================================================
subroutine set_unidirectional_beam
!
! Turns the markers into a cold beam along the magnetic field: pitch +1 for all markers and a marker
! density of beam_density_fraction times the background density.
!
    use gorilla_applets_types_mod, only: in, start

    if (.not.in%boole_unidirectional_beam) return

    if (in%boole_antithetic_variate) then
        print*, 'Error: boole_unidirectional_beam requires boole_antithetic_variate = .false.'
        stop
    endif

    start%pitch = 1.0_dp
    start%density = in%density*in%beam_density_fraction

    print*, 'Unidirectional beam: pitch 1, marker density / background density = ', in%beam_density_fraction

end subroutine set_unidirectional_beam

! ====================================================================
subroutine write_collision_relaxation_diagnostics(file_unit, time, x, pitch, energy_eV, lost, u_b, temp_b)
!
! Writes one row of marker and background reservoir totals for the energy and momentum conserving
! collisions (marker species 1, cylindrical coordinates). Markers carry
! weights%w/n_particles physical particles, the reservoir of a tetrahedron dens_mat*tetr_volume
! particles of each background species, or with reservoir capacities its share of the cell capacities
! for flow (P_b, L_b) and temperature (E_b) (u_b, temp_b: species x tetrahedron); P_b, E_b and L_b sum
! over all background species including the electrons, <u_par>_b, <T>_b, min T_b, max|u_par|_b are
! for the first ion species; sums are in cgs, velocities are normalised by v0. Lost markers keep their state at the
! boundary (update_start_type), so the _lost columns are what left the domain.
! Parallel momentum P = sum m v_par is not an invariant in a torus (mirror force, varying b); the
! canonical toroidal angular momentum L = sum (m v_par h_phi + q/c A_phi) of the markers plus
! sum m_b u_par h_phi of the background is, up to the h_phi difference between a marker and the
! centroid of its tetrahedron. Background averages <.>_b are taken over the tetrahedra inside
! flux_threshold_for_elimination when markers outside it are eliminated, else over all.
!
! Columns: time [s], <v_par>_m/v0, <u_par>_b/v0, P_m, P_b, P_lost, E_m, E_b, E_lost, E_total,
!          L_m, L_b, L_lost, L_total, <T>_b [eV], T_m [eV] (kinetic energy in the frame moving
!          with <v_par>_m), min T_b [eV], max |u_par|_b/v0, number of confined markers,
!          <T>_e [eV], min T_e [eV] (electrons, last background species)
!
    use gorilla_applets_types_mod, only: in, c, start, weights
    use constants, only: ev2erg, clight, pi
    use tetra_physics_mod, only: tetra_physics
    use tetra_grid_mod, only: tetra_grid, verts_rphiz
    use find_tetra_mod, only: find_tetra
    use utils_data_pre_and_post_processing_mod, only: normalised_poloidal_flux

    integer, intent(in)                  :: file_unit
    real(dp), intent(in)                 :: time
    real(dp), dimension(:,:), intent(in) :: x
    real(dp), dimension(:), intent(in)   :: pitch, energy_eV
    logical, dimension(:), intent(in)    :: lost
    real(dp), dimension(:,:), intent(in) :: u_b, temp_b

    real(dp), dimension(size(pitch))     :: w_phys, w_lost, v, vpar, p_phi
    real(dp), dimension(size(c%tetr_volume)) :: n_b, n_t, n_e, h_phi_b, cell_share
    logical, dimension(size(c%tetr_volume))  :: region
    real(dp), dimension(3) :: x_n, z, centroid
    real(dp), dimension(3,4) :: verts
    real(dp) :: m_t, q_t, n_m, p_m, e_m, n_bt, p_b, e_b, p_lost, e_lost, l_m, l_b, l_lost, &
                vpar_mean, temp_m, vpar_n, vperp_n
    integer :: n, i, k, j, ind_tetr, iface

    m_t = start%particle_mass(1)
    q_t = start%particle_charge(1)

    w_phys = merge(0.0_dp, real(weights%w(:,1), dp)/in%n_particles, lost)
    w_lost = merge(real(weights%w(:,1), dp)/in%n_particles, 0.0_dp, lost)
    v = sqrt(2.0_dp*energy_eV*ev2erg/m_t)
    vpar = pitch*v

    !canonical toroidal angular momentum at the marker positions (zero weight where it cannot be located)
    p_phi = 0.0_dp
    do n = 1, size(pitch)
        if (real(weights%w(n,1), dp).eq.0.0_dp) cycle
        x_n = x(:,n)
        vpar_n = vpar(n)
        vperp_n = sqrt(max(v(n)**2 - vpar_n**2, 0.0_dp))
        call find_tetra(x_n, vpar_n, vperp_n, ind_tetr, iface)
        if (ind_tetr.eq.-1) cycle
        z = x_n - tetra_physics(ind_tetr)%x1
        p_phi(n) = m_t*vpar(n)*(tetra_physics(ind_tetr)%h2_1 + sum(tetra_physics(ind_tetr)%gh2*z)) + &
                   q_t/clight*(tetra_physics(ind_tetr)%Aphi1 + sum(tetra_physics(ind_tetr)%gAphi*z))
    enddo

    p_lost = m_t*sum(w_lost*vpar)
    e_lost = sum(w_lost*energy_eV)*ev2erg
    l_lost = sum(w_lost*p_phi)
    n_m = sum(w_phys)
    p_m = m_t*sum(w_phys*vpar)
    e_m = sum(w_phys*energy_eV)*ev2erg
    l_m = sum(w_phys*p_phi)
    vpar_mean = p_m/(m_t*n_m)
    temp_m = 2.0_dp/3.0_dp*(e_m/n_m - 0.5_dp*m_t*vpar_mean**2)/ev2erg

    do i = 1, size(c%tetr_volume)
        do k = 1, 4
            verts(:,k) = verts_rphiz(:,tetra_grid(i)%ind_knot(k))
        enddo
        verts(2,2:4) = verts(2,1) + modulo(verts(2,2:4) - verts(2,1) + pi, 2.0_dp*pi) - pi
        centroid = sum(verts, dim=2)/4.0_dp
        z = centroid - tetra_physics(i)%x1
        h_phi_b(i) = tetra_physics(i)%h2_1 + sum(tetra_physics(i)%gh2*z)
        region(i) = .true.
        if (in%boole_eliminate_particles_outside_flux) region(i) = normalised_poloidal_flux( &
            tetra_physics(i)%Aphi1 + sum(tetra_physics(i)%gAphi*z)).le.in%flux_threshold_for_elimination
    enddo

    !conserved background totals: with reservoir capacities (set_reservoir_capacities) a cell counts its
    !capacity for the flow (P_b, L_b) and for the temperature (E_b) instead of its physical content,
    !shared equally by its tetrahedra (which all have the cell's flow and temperature)
    if (c%capacity_particles_flow.gt.0.0_dp) then
        do i = 1, size(c%tetr_volume)
            k = c%cell_of_tetr(i)
            cell_share(i) = 1.0_dp/real(c%cell_start(k+1) - c%cell_start(k), dp)
        enddo
    endif
    p_b = 0.0_dp
    e_b = 0.0_dp
    l_b = 0.0_dp
    do j = 1, c%n
        if (c%capacity_particles_flow.gt.0.0_dp) then
            n_b = c%capacity_particles_flow*cell_share
            n_t = c%capacity_particles_temperature*cell_share
        else
            n_b = c%dens_mat(j,:)*c%tetr_volume
            n_t = n_b
        endif
        p_b = p_b + c%mass(j)*sum(n_b*u_b(j,:))
        e_b = e_b + sum(n_t*(1.5_dp*temp_b(j,:)*ev2erg + 0.5_dp*c%mass(j)*u_b(j,:)**2))
        l_b = l_b + c%mass(j)*sum(n_b*u_b(j,:)*h_phi_b)
    enddo
    n_e = c%dens_mat(c%n,:)*c%tetr_volume
    n_b = c%dens_mat(1,:)*c%tetr_volume
    n_bt = sum(n_b, mask=region)

    write(file_unit,'(18ES17.9,I10,2ES17.9)') time, vpar_mean/start%v0(1), &
        sum(n_b*u_b(1,:), mask=region)/n_bt/start%v0(1), p_m, p_b, p_lost, e_m, e_b, e_lost, e_m + e_b + e_lost, &
        l_m, l_b, l_lost, l_m + l_b + l_lost, sum(n_b*temp_b(1,:), mask=region)/n_bt, temp_m, &
        minval(temp_b(1,:)), maxval(abs(u_b(1,:)))/start%v0(1), count((.not.lost).and.(real(weights%w(:,1), dp).ne.0.0_dp)), &
        sum(n_e*temp_b(c%n,:), mask=region)/sum(n_e, mask=region), minval(temp_b(c%n,:))
    flush(file_unit)

end subroutine write_collision_relaxation_diagnostics

! ====================================================================
subroutine write_collision_relaxation_profiles
!
! Final state of the conserving collisions for radial profiles (cylindrical coordinates):
! background_reservoir.dat: per tetrahedron s, R, Z, physical volume [cm^3], density, u_par/v0, T [eV]
!                          (first ion species), reservoir cell, T_e [eV]
!                          (s, R, Z at the centroid, s = normalised poloidal flux)
! markers_final.dat:       per marker s, R, Z, v_par/v0, energy [eV], physical weight, lost flag
!
    use gorilla_applets_types_mod, only: in, c, start, weights
    use constants, only: pi, ev2erg
    use tetra_physics_mod, only: tetra_physics
    use tetra_grid_mod, only: tetra_grid, verts_rphiz
    use find_tetra_mod, only: find_tetra
    use utils_data_pre_and_post_processing_mod, only: normalised_poloidal_flux

    real(dp), dimension(3,4) :: verts
    real(dp), dimension(3) :: centroid, x_n, z
    real(dp) :: s_n, v, vpar_n, vperp_n
    integer :: i, k, n, ind_tetr, iface, file_unit

    open(newunit=file_unit, file='background_reservoir.dat', status='replace')
    write(file_unit,'(A)') '#s R Z volume density u_par/v0 T cell T_e'
    do i = 1, size(c%tetr_volume)
        do k = 1, 4
            verts(:,k) = verts_rphiz(:,tetra_grid(i)%ind_knot(k))
        enddo
        verts(2,2:4) = verts(2,1) + modulo(verts(2,2:4) - verts(2,1) + pi, 2.0_dp*pi) - pi
        centroid = sum(verts, dim=2)/4.0_dp
        z = centroid - tetra_physics(i)%x1
        s_n = normalised_poloidal_flux(tetra_physics(i)%Aphi1 + sum(tetra_physics(i)%gAphi*z))
        write(file_unit,'(7ES17.9,I10,ES17.9)') s_n, centroid(1), centroid(3), c%tetr_volume(i), c%dens_mat(1,i), &
            c%vpar_mat(1,i)/start%v0(1), c%temp_mat(1,i), c%cell_of_tetr(i), c%temp_mat(c%n,i)
    enddo
    close(file_unit)

    open(newunit=file_unit, file='markers_final.dat', status='replace')
    write(file_unit,'(A)') '#s R Z v_par/v0 energy_eV weight lost'
    do n = 1, in%num_particles
        if (real(weights%w(n,1), dp).eq.0.0_dp) cycle
        x_n = start%x(:,n,1)
        v = sqrt(2.0_dp*start%energy(n,1)*ev2erg/start%particle_mass(1))
        vpar_n = start%pitch(n,1)*v
        vperp_n = sqrt(max(v**2 - vpar_n**2, 0.0_dp))
        s_n = -1.0_dp
        call find_tetra(x_n, vpar_n, vperp_n, ind_tetr, iface)
        if (ind_tetr.ne.-1) s_n = normalised_poloidal_flux(tetra_physics(ind_tetr)%Aphi1 + &
                                  sum(tetra_physics(ind_tetr)%gAphi*(x_n - tetra_physics(ind_tetr)%x1)))
        write(file_unit,'(6ES17.9,I3)') s_n, start%x(1,n,1), start%x(3,n,1), vpar_n/start%v0(1), start%energy(n,1), &
            real(weights%w(n,1), dp)/in%n_particles, merge(1, 0, start%lost(n,1))
    enddo
    close(file_unit)

end subroutine write_collision_relaxation_profiles

end module utils_helical_core_mod
