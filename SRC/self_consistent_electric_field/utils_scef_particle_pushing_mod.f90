module utils_scef_particle_pushing_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    !Debug dumps of treat_particles_that_are_lost_but_should_not_be (stdout and pushing_problems.dat)
    !are capped: after a bad potential update they can repeat millions of times (18 GB of log in one run)
    integer, parameter :: max_problem_dumps = 1000
    integer :: n_problem_dumps = 0

    !Radial flux recording (in%flux_n_time_bins > 0): net weighted crossings of each flux surface (vertex index
    !k = 1..grid_size(1)+1; outward = +), per time bin of the tracing time and per marker group (n mod
    !n_flux_groups, for batch-means errors). Thread-private accumulation, summed after the marker loop.
    integer, parameter :: n_flux_groups = 8
    real(dp), dimension(:,:,:), allocatable :: flux_local
    !$omp threadprivate(flux_local)
    !Shell density per time bin (same bins and groups): weighted time spent in each flux shell
    real(dp), dimension(:,:,:), allocatable :: shell_time_local
    !$omp threadprivate(shell_time_local)

contains

subroutine parallelised_particle_pushing(species,j,boole_diffusion_coefficient,n_particles_in)

    use gorilla_applets_types_mod, only: counter, c, in, time_t, moment_specs, counter_t, particle_status_t, start, exit_data, s, &
    g, maximum_s, weights, one_d
    use tetra_grid_mod, only: ntetr
    use tetra_grid_settings_mod, only: grid_size
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    use utils_parallelised_particle_pushing_mod, only: print_progress, handle_lost_particles, add_local_tetr_moments_to_output, &
    add_local_counter_to_counter, initialise_loop_variables, carry_out_collisions, update_exit_data, &
    initialise_seed_for_random_numbers_for_each_thread
    use russian_roulette_mod, only: play_russian_roulette, rr, local_rr_t, initiate_local_rr
    use constants, only: ev2erg


    integer, intent(in)                               :: species, j
    integer, intent(in), optional                     :: n_particles_in
    logical, intent(in)                               :: boole_diffusion_coefficient
    integer                                           :: kpart, iantithetic, ind_tetr, iface, n_particles
    integer                                           :: p, l, n, i, k
    real(dp), dimension(3)                            :: x
    real(dp)                                          :: vpar,vperp, t_step_s, v, v_save,vpar_save, vperp_save, t_tot, v_init
    type(time_t)                                      :: t
    type(counter_t)                                   :: local_counter
    type(particle_status_t)                           :: particle_status
    complex(dp), dimension(:,:), allocatable          :: local_tetr_moments
    type(local_rr_t)                                  :: local_rr
    real(dp), dimension(10)                           :: particle_state_for_rr
    real(dp), dimension(:), allocatable               :: marker_shell, shell_sum, shell_sum_sq
    real(dp), dimension(:,:,:), allocatable           :: flux_total, shell_time_total

    if (present(n_particles_in)) then
        n_particles = n_particles_in
    else
        n_particles = in%num_particles
    endif

    maximum_s = 0.0_dp


    allocate(local_tetr_moments(moment_specs%n_moments,ntetr))
    kpart = 0
    iantithetic = 1
    if (in%boole_antithetic_variate) iantithetic = 2

    if (boole_diffusion_coefficient) then
        s%delta_s = 0.0_dp
        s%delta_s_squared = 0.0_dp
        s%check = 0
        s%f_v = 0
    endif

    t_tot = 0.0_dp

    if ((in%flux_n_time_bins.gt.0).and.(.not.boole_diffusion_coefficient)) then
        allocate(flux_total(grid_size(1)+1, in%flux_n_time_bins, n_flux_groups))
        flux_total = 0.0_dp
        allocate(shell_time_total(grid_size(1), in%flux_n_time_bins, n_flux_groups))
        shell_time_total = 0.0_dp
    endif

    !Each marker's density contribution per flux shell (sum and sum of squares over the markers) gives the
    !statistical error of the shell densities, used for the noise-based stopping criteria
    allocate(marker_shell(grid_size(1)), shell_sum(grid_size(1)), shell_sum_sq(grid_size(1)))
    shell_sum = 0.0_dp
    shell_sum_sq = 0.0_dp
    if (.not.boole_diffusion_coefficient) then
        if (.not.allocated(one_d%marker_sum)) allocate(one_d%marker_sum(grid_size(1),2), one_d%marker_sum_sq(grid_size(1),2))
        one_d%marker_sum(:,species) = 0.0_dp
        one_d%marker_sum_sq(:,species) = 0.0_dp
    endif

    !$OMP PARALLEL DEFAULT(NONE) &
    !$OMP& SHARED(counter, kpart,species, in, c, iantithetic, start, j, s, boole_diffusion_coefficient,n_particles,rr,weights, &
    !$OMP& one_d, flux_total, shell_time_total) &
    !$OMP& REDUCTION(+:t_tot) &
    !$OMP& PRIVATE(p,l,n,i,x,v_save,vpar,vperp,t,ind_tetr,iface,local_tetr_moments,local_counter,particle_status,t_step_s,k,v, &
    !$OMP& vpar_save, vperp_save, particle_state_for_rr, v_init) &
    !$OMP& FIRSTPRIVATE(local_rr,marker_shell,shell_sum,shell_sum_sq)
    if (omp_get_thread_num().eq.0) print*, 'get number of threads', omp_get_num_threads()
    if ((in%flux_n_time_bins.gt.0).and.(.not.boole_diffusion_coefficient)) then
        allocate(flux_local(size(flux_total,1), size(flux_total,2), size(flux_total,3)))
        flux_local = 0.0_dp
        allocate(shell_time_local(size(shell_time_total,1), size(shell_time_total,2), size(shell_time_total,3)))
        shell_time_local = 0.0_dp
    endif
    !Dynamic scheduling: marker lifetimes differ by orders of magnitude (long-lived ions in the core),
    !so fixed blocks of markers per thread leave most threads idle. The random numbers are seeded per
    !marker (pair), so the result does not depend on which thread pushes which marker.
    !$OMP DO SCHEDULE(dynamic,1)

    !Loop over particles
    do p = 1,n_particles/iantithetic

        if (.not.in%boole_precalc_collisions) call initialise_seed_for_random_numbers_for_each_thread(p, j)

        do l = 1,iantithetic
            n = (p-1)*iantithetic+l
            !$omp atomic update
            kpart = kpart + 1 !in general not equal to n because of parallelisation
            call print_progress(n_particles,kpart,n)

            call initialise_loop_variables(l, n, local_counter,particle_status,t,local_tetr_moments,x,vpar,vperp,species)
            marker_shell = 0.0_dp

            i = 0

            if (rr%boole_russian_roulette) call initiate_local_rr(local_rr,100)

    ! if (s%s0.lt.2.0d-2) then
    !      open(1000+n)
    ! endif
            v_init = sqrt(vpar**2+vperp**2)

            do while (t%confined.lt.start%t(species))

                i = i+1

                vpar_save = vpar
                vperp_save = vperp
                v_save = sqrt(vpar_save**2+vperp_save**2)

                if (in%boole_collisions) then
                    call carry_out_collisions(i, n, t, x, vpar,vperp,ind_tetr, iface, species, in%i_collision_mode)
                    t%step = t%step/start%v0(species) !in carry_out_collisions, t%step is initiated as a length, so you need to divide by v0
                endif

                v = sqrt(vpar**2+vperp**2)

                if (rr%boole_russian_roulette.and.(i.gt.1)) then
                    if (local_rr%boole_eliminated) then
                        call initiate_next_split_particle(local_rr,vpar,vperp,t,x,ind_tetr,iface,particle_status,n,species)
                        if (local_rr%boole_eliminated) exit
                    else
                        particle_state_for_rr = (/vpar,vperp,t%confined,t%remain,t%step,x,dble(ind_tetr),dble(iface)/)
                        block
                            real(dp) :: w_rr
                            w_rr = real(weights%w(n,species),dp)
                            call play_russian_roulette(w_rr,v,v_save,particle_state_for_rr,local_rr)
                            weights%w(n,species) = cmplx(w_rr,0.0_dp,kind=dp)
                        end block
                    endif
                endif

                if (boole_diffusion_coefficient) then
                    t_step_s = start%t(species)/s%k - (t%confined - start%t(species)/s%k*int(t%confined/(start%t(species)/s%k)))
                    k = int(t%confined/(start%t(species)/s%k)) + 1
                else
                    k = 1.0_dp !if boole_diffusion_coefficient.eqv..false., k is meaningless
                endif

                call orbit_timestep_gorilla_self_consistent_ef(x,vpar,vperp,t,particle_status,ind_tetr,iface,n,&
                &local_tetr_moments, local_counter, species, j, t_step_s, k, boole_diffusion_coefficient,local_rr,marker_shell)

                t%confined = t%confined + t%step - t%remain
                t_tot = t_tot + t%step - t%remain



                if ((ind_tetr.eq.-1).and.(.not.rr%boole_russian_roulette)) then
                    call handle_lost_particles(local_counter, particle_status%lost)
                    exit
                endif
            enddo

            !print*, 'Confinement time for particle ', n, ' (species ', species, '): ', t%confined
            !print*, 'energy change for particle', n, ' (species ', species, '):', &
            !v**2*start%particle_mass(species)/(ev2erg*2*start%energy(n,species))

    ! if (s%s0.lt.2.0d-2) then
    !      close(1000+n)
    ! endif

            !$omp critical
            counter%integration_steps = counter%integration_steps + i
            c%maxcol = max(dble(i)/dble(c%randcoli),c%maxcol)
            call add_local_counter_to_counter(local_counter)
            !$omp end critical
            call update_exit_data(particle_status%lost,t%confined,x,vpar,vperp,i,n,species_in=species)
            shell_sum = shell_sum + marker_shell
            shell_sum_sq = shell_sum_sq + marker_shell**2
            !start keeps the birth state (no update_start_type): SCEF never continues markers, and the
            !electrons are started from the ion birth positions after the ions have been pushed
        enddo
        !$omp critical
        call add_local_tetr_moments_to_output(local_tetr_moments,species)
        if (.not.boole_diffusion_coefficient) then
            one_d%marker_sum(:,species) = one_d%marker_sum(:,species) + shell_sum
            one_d%marker_sum_sq(:,species) = one_d%marker_sum_sq(:,species) + shell_sum_sq
        endif
        !$omp end critical
    enddo !n
    !$OMP END DO
    if (allocated(flux_local)) then
        !$omp critical (scef_flux_sum)
        flux_total = flux_total + flux_local
        shell_time_total = shell_time_total + shell_time_local
        !$omp end critical (scef_flux_sum)
        deallocate(flux_local, shell_time_local)
    endif
    !$OMP END PARALLEL
    if (allocated(flux_total)) then
        call write_radial_flux(species, j, n_particles, flux_total)
        call write_shell_density(species, j, n_particles, shell_time_total)
        deallocate(flux_total, shell_time_total)
    endif

    !The serial code after this (e.g. the electron random walk) draws from the master thread's stream, whose
    !last per-marker seed depends on the dynamic schedule: reset it to a fixed state
    if (.not.in%boole_precalc_collisions) call initialise_seed_for_random_numbers_for_each_thread(n_particles+1, j)

    print*, 'Total tracing time of all particles divided by number of particles is: ', t_tot/n_particles, 's'

end subroutine parallelised_particle_pushing

subroutine orbit_timestep_gorilla_self_consistent_ef(x,vpar,vperp,t,particle_status,ind_tetr,iface, n,local_tetr_moments, &
                                local_counter,species, j, t_step_s, k, boole_diffusion_coefficient,local_rr,marker_shell)

    use pusher_tetra_rk_mod, only: pusher_tetra_rk
    use pusher_tetra_poly_mod, only: pusher_tetra_poly
    use tetra_physics_mod, only: tetra_physics
    use gorilla_settings_mod, only: ipusher, poly_order, optional_quantities_type
    use orbit_timestep_gorilla_mod, only: check_coordinate_domain
    use supporting_functions_mod, only: vperp_func
    use find_tetra_mod, only: find_tetra
    use gorilla_applets_types_mod, only: counter_t, particle_status_t, g, start, s, in, time_t, maximum_s, weights
    use tetra_grid_settings_mod, only: grid_kind, sfc_s_min
    use utils_orbit_timestep_mod, only: identify_particles_entering_annulus, update_local_tetr_moments, &
                                        initialize_constants_of_motion, compute_radial_fluxes, calc_particle_jperp, &
                                        calc_particle_weights_and_jperp
    use constants, only: echarge
    use russian_roulette_mod, only: play_russian_roulette, rr, local_rr_t

    integer, intent(in)                          :: species, j, n
    logical, intent(in)                          :: boole_diffusion_coefficient
    real(dp), intent(inout)                      :: t_step_s
    type(counter_t), intent(inout)               :: local_counter
    type(particle_status_t), intent(inout)       :: particle_status
    type(time_t)                                 :: t
    real(dp), dimension(3), intent(inout)        :: x
    complex(dp), dimension(:,:), intent (inout)  :: local_tetr_moments
    real(dp), intent(inout)                      :: vpar,vperp
    integer, intent(inout)                       :: ind_tetr,iface
    real(dp), dimension(3)                       :: z_save, x_save, z_save_at_x_save
    real(dp)                                     :: t_pass,perpinv, vpar_save, vperp_save
    logical                                      :: boole_t_finished, boole_lost_inside, mirror_condition, boole_count_moments
    integer                                      :: ind_tetr_save,iper_phi,k,i,ns_marker
    type(optional_quantities_type)               :: optional_quantities
    real(dp)                                     :: tau, v, t_pusher, v_save, vpar_init, vperp_init, critical_distance
    type(local_rr_t)                             :: local_rr
    real(dp), dimension(10)                      :: particle_state_for_rr
    real(dp), dimension(:), intent(inout), optional :: marker_shell   !this marker's density contribution per flux shell


    v = sqrt(vpar**2+vperp**2)
    if(.not.particle_status%initialized) then !If orbit_timestep is called for the first time without grid position
        call check_coordinate_domain(x) !Check coordinate domain (optionally perform modulo operation)
        call find_tetra(x,vpar,vperp,ind_tetr,iface) !Find tetrahedron index and face index for position x
        if(ind_tetr.eq.-1) then !If particle doesn't lie inside any tetrahedron
            t%remain = t%step
            return
        endif
        z_save = x-tetra_physics(ind_tetr)%x1
        if ((j.eq.1).or.(.not.in%boole_static_ne)) then
            if (boole_diffusion_coefficient) then
                !Calibration: uniform weight 1/n_particles so delta_s statistics are unweighted.
                weights%w(n,species) = 1.0_dp/s%n_particles
                call calc_particle_jperp(n, z_save, vperp, ind_tetr, species)
            else
                !Phi fixed to 0 in the Boltzmann f so the source normalisation is not shifted by the
                !self-consistent electric potential (SCEF-specific).
                call calc_particle_weights_and_jperp(n,z_save,vpar,vperp,ind_tetr,species, &
                                                     boole_include_potential_in = .false.)
            endif
        endif
        !electrons start at the ion positions with the ion weights (quasineutral start); not in the
        !diffusion-coefficient calibration, which initialises the calibrated species on its own
        if ((.not.in%boole_static_ne).and.(species.eq.2).and.(.not.boole_diffusion_coefficient)) then
            start%x(:,n,2) = start%x(:,n,1)
            weights%w(n,2) = weights%w(n,1)
        endif
        particle_status%initialized = .true.
    endif

    if(t%step.eq.0.0_dp) return !Exit the subroutine after initialization, if time step equals zero
    if(particle_status%initialized) z_save = x-tetra_physics(ind_tetr)%x1
    call initialize_constants_of_motion(vperp,z_save,ind_tetr,perpinv)
    t%remain = t%step
    boole_t_finished = .false.
    local_counter%tetr_pushings = local_counter%tetr_pushings -1 !set tetr_pushings to -1 because when entering the loop it will go back to one without pushing
    vpar_init = vpar
    vperp_init = vperp

    do !Loop for tetrahedron pushings until t%step is reached
        local_counter%tetr_pushings = local_counter%tetr_pushings +1

        if(ind_tetr.eq.-1) then
            mirror_condition = .not.(x(1).gt.1.01_dp*sfc_s_min)
            if (in%boole_static_ne) mirror_condition = (.not.(x(1).gt.1.01_dp*sfc_s_min)).or.(.not.(x(1).lt.0.99_dp))
            if(mirror_condition) then !.or.(.not.(x(1).lt.0.99_dp)) <-- include this if you also want a mirror term at s=1
                call mirror_particles_on_domain_boundaries(x,vpar,n,ind_tetr,iface,z_save,perpinv,ind_tetr_save)
                if (ind_tetr.eq.-1) exit
            elseif (x(1).lt.0.99_dp) then
                call treat_particles_that_are_lost_but_should_not_be(z_save_at_x_save,ind_tetr_save,z_save,x_save,x,vpar,vperp, &
                                                                     perpinv,ind_tetr,vpar_save,vperp_save,vpar_init,vperp_init)
            else
                exit
            endif
        endif

        ind_tetr_save = ind_tetr
        x_save = x
        z_save_at_x_save = z_save
        vpar_save = vpar
        vperp_save = vperp!_func(z_save_at_x_save,perpinv,ind_tetr_save)
        v_save = sqrt(vpar_save**2+vperp**2)
        t_pusher = t%remain
        if (boole_diffusion_coefficient) t_pusher = min(t%remain,t_step_s)

        select case(ipusher) !Calculate trajectory
            case(1)
                call pusher_tetra_rk(ind_tetr,iface,x,vpar,z_save,t%remain,t_pass,boole_t_finished,iper_phi)
            case(2)
                call pusher_tetra_poly(poly_order,ind_tetr,iface,x,vpar,z_save,t_pusher, &
                                                    & t_pass,boole_t_finished,iper_phi,optional_quantities)
        end select

        vperp = vperp_func(z_save,perpinv,ind_tetr_save) !Compute vperp from position
        v = sqrt(vperp**2+vpar**2)

        if (boole_diffusion_coefficient) then
            if (boole_t_finished.and.(t%remain.ge.t_step_s)) then
                if (t%remain.gt.t_step_s) boole_t_finished = .false.
                t_step_s = start%t(species)/s%k + t_pass
                local_counter%tetr_pushings = local_counter%tetr_pushings -1
                critical_distance = 1.0_dp-s%s0
                if (abs(x(1)-s%s0).gt.critical_distance) s%boole_large_distance(n)=.true.

                !$omp critical
                s%delta_s(k) = s%delta_s(k) + (x(1) - s%s0)*weights%w(n,species)
                s%delta_s_squared(k) = s%delta_s_squared(k) + (x(1) - s%s0)**2*weights%w(n,species)
                if (s%boole_large_distance(n)) then !delete contribution to delta_s, double contribution to delta_s_squared
                    s%delta_s(k) = s%delta_s(k) - (x(1) - s%s0)*weights%w(n,species)
                    s%delta_s_squared(k) = s%delta_s_squared(k) + (x(1) - s%s0)**2*weights%w(n,species)
                endif
                s%check(k) = s%check(k) + 1
                i = min(int(s%j/10*v/start%v0(species))+1, s%j)
                if (int(10*v/start%v0(species))+1.gt.s%j) print*, 'ATTENTION: particle is faster than 10*v_t'
                s%f_v(k,i) = s%f_v(k,i) + (x(1) - s%s0)**2/s%n_particles
                !if (n.eq.1520) write(71,*) s%time(k), x, vpar, vperp
                !$omp end critical
                ! if (s%s0.lt.2.0d-2) then
                !      write(1000+n,*) s%time(k), x, vpar, v
                ! endif
                k = k+1
            endif
        endif

        t%remain = t%remain - t_pass
        t_step_s = t_step_s - t_pass

        if (allocated(flux_local)) call record_radial_crossing(ind_tetr_save, ind_tetr, x, &
                                            t%confined + t%step - t%remain, start%t(species), real(weights%w(n,species),dp), n)
        if (allocated(shell_time_local)) call record_shell_time(ind_tetr_save, t%confined + t%step - t%remain - 0.5_dp*t_pass, &
                                            start%t(species), real(weights%w(n,species),dp)*t_pass, n)

        !Leave the build-up phase at the start of the window out of the moments (moment_skip_time, midpoint of the
        !push as in record_shell_time); run_scef_iterations rescales the normalisation to the remaining window
        boole_count_moments = .true.
        if ((in%moment_skip_time(species).gt.0.0_dp).and.(.not.boole_diffusion_coefficient)) boole_count_moments = &
            (t%confined + t%step - t%remain - 0.5_dp*t_pass).ge.in%moment_skip_time(species)
        if (boole_count_moments) then
            call update_local_tetr_moments(local_tetr_moments,ind_tetr_save,n,optional_quantities,species)
            if (present(marker_shell) .and. allocated(g%shell_of_prism)) then
                ns_marker = g%shell_of_prism((ind_tetr_save-1)/3+1)
                marker_shell(ns_marker) = marker_shell(ns_marker) + real(weights%w(n,species))*optional_quantities%t_hamiltonian
            endif
        endif
        if((grid_kind.eq.2).or.(grid_kind.eq.3)) call compute_radial_fluxes(ind_tetr_save,ind_tetr,x)

        if (rr%boole_russian_roulette) then
            particle_state_for_rr = (/vpar,vperp,t%confined,t%remain,t%step,x,dble(ind_tetr),dble(iface)/)
            block
                real(dp) :: w_rr
                w_rr = real(weights%w(n,species),dp)
                call play_russian_roulette(w_rr,v,v_save,particle_state_for_rr,local_rr)
                weights%w(n,species) = cmplx(w_rr,0.0_dp,kind=dp)
            end block
        endif

        if(boole_t_finished.or.local_rr%boole_eliminated) then !Orbit stops within cell, because "flight"-time t%step has finished
            exit
        endif

        ! !$omp critical
        ! if (x(1).gt.maximum_s) then
        !     !print*, 'maximum s-value increased to ', x(1)
        !     maximum_s = x(1)
        ! endif
        ! !$omp end critical

    enddo !Loop for tetrahedron pushings

end subroutine orbit_timestep_gorilla_self_consistent_ef

subroutine initiate_next_split_particle(local_rr,vpar,vperp,t,x,ind_tetr,iface,particle_status,n,species)

    use gorilla_applets_types_mod, only : particle_status_t, time_t, weights
    use russian_roulette_mod, only: local_rr_t, prepare_next_split_particle

    type(local_rr_t):: local_rr
    real(dp) :: vpar,vperp
    integer :: ind_tetr, iface, n, species
    type(time_t) :: t
    real(dp), dimension(3) :: x
    type(particle_status_t) :: particle_status
    integer :: id

    call prepare_next_split_particle(local_rr,id)

    if (local_rr%boole_eliminated.eqv..false.) then

        vpar =                    local_rr%particle_state(id,1)
        vperp =                   local_rr%particle_state(id,2)
        t%confined =              local_rr%particle_state(id,3)
        t%remain =                local_rr%particle_state(id,4)
        t%step =                  local_rr%particle_state(id,5)
        x =                       local_rr%particle_state(id,6:8)
        ind_tetr =                int(local_rr%particle_state(id,9))
        iface =                   int(local_rr%particle_state(id,10))
        weights%w(n,species) = local_rr%weight(id)

        particle_status%lost = .false.
        particle_status%initialized = .true.
        particle_status%exit = .false.
    endif

end subroutine initiate_next_split_particle

subroutine mirror_particles_on_domain_boundaries(x,vpar,n,ind_tetr,iface,z_save,perpinv,ind_tetr_save)

    use supporting_functions_mod, only: vperp_func
    use tetra_grid_settings_mod, only: sfc_s_min, n_field_periods
    use find_tetra_mod, only: find_tetra
    use gorilla_settings_mod, only: poly_order
    use constants, only: pi

    real(dp), dimension(3), intent(inout) :: x, z_save
    real(dp), intent(in) :: perpinv
    real(dp), intent(inout) :: vpar
    integer, intent(in) :: n, ind_tetr_save
    integer, intent(inout) :: ind_tetr, iface
    real(dp) :: vperp
    real(dp), dimension(3) :: x_new
    logical :: boole_diag = .true.

    x_new = (/x(1),-x(2)+2*pi,-x(3)+2*pi/n_field_periods/)
    vpar = -vpar
    vperp = vperp_func(z_save,perpinv,ind_tetr_save)
    call find_tetra(x_new,vpar,vperp,ind_tetr,iface)

    if (.not.(x(1).gt.sfc_s_min)) then
        !if (boole_diag) print*, "particle ", n, " is being pushed across the central annulus at s = ", x(1)
    else
        !if (boole_diag) print*, "particle ", n, " is being mirrored at s = ", x(1)
    endif
    if (ind_tetr.eq.-1) then
        if (boole_diag) print*, "ATTENTION: particle pushing was unsuccessful, vperp "
        if (boole_diag) print*, "x = ", x_new
        if (boole_diag) print*, "vpar, vperp = ", vpar, vperp
    else
        !if (boole_diag) print*, "particle pushing was successful"
        x = x_new
    endif

end subroutine mirror_particles_on_domain_boundaries

subroutine treat_particles_that_are_lost_but_should_not_be(z_save_at_x_save,ind_tetr_save,z_save,x_save,x,vpar,vperp, &
                                                            perpinv,ind_tetr,vpar_save,vperp_save,vpar_init,vperp_init)

    use gorilla_applets_types_mod, only: filenames
    use utils_orbit_timestep_mod, only: initialize_constants_of_motion
    use supporting_functions_mod, only: vperp_func

    integer, intent(in)                          :: ind_tetr_save
    real(dp), dimension(3), intent(in)           :: z_save_at_x_save, x_save
    real(dp), dimension(3), intent(inout)        :: x, z_save
    real(dp), intent(inout)                      :: vpar,vperp, perpinv, vpar_save, vperp_save, vpar_init,vperp_init
    integer, intent(inout)                       :: ind_tetr
    real(dp)                                     :: v
    integer                                      :: problem_unit
    logical                                      :: boole_dump

    vperp      = vperp_func(z_save,          perpinv,ind_tetr_save)

    !$omp critical (scef_problem_dumps)
    n_problem_dumps = n_problem_dumps + 1
    boole_dump = (n_problem_dumps.le.max_problem_dumps)
    if (boole_dump) then
        print*, 'This should not happen.'
        print*, 'x_save, vpar_save, vperp_save = ', x_save, vpar_save, vperp_save
        print*, 'x, vpar, vperp = ', x, vpar, vperp
        print*, 'vpar/vpar_init, vperp/vperp_init = ', vpar/vpar_init, vperp/vperp_init
        open(newunit = problem_unit, file = filenames%pushing_problems, position = 'append')
        write(problem_unit,*) 'x_save, vpar_save, vperp_save = ', x_save, vpar_save, vperp_save
        write(problem_unit,*) 'x, vpar, vperp = ', x, vpar, vperp
        close(problem_unit)
        if (n_problem_dumps.eq.max_problem_dumps) print*, 'Further pushing-problem dumps are suppressed.'
    endif
    !$omp end critical (scef_problem_dumps)

    !Continue tracing the particle from the previous tetrahedron crossing:
    !this time half the value of vpar to avoid running into the same problem again
    v = sqrt(vpar_save**2+vperp_save**2)
    vpar = 0.5_dp*vpar_save
    vperp = sqrt(v**2-vpar**2)
    call initialize_constants_of_motion(vperp,z_save_at_x_save,ind_tetr_save,perpinv)
    x = x_save
    ind_tetr = ind_tetr_save
    z_save = z_save_at_x_save

end subroutine treat_particles_that_are_lost_but_should_not_be

subroutine record_radial_crossing(ind_tetr_old, ind_tetr_new, x, t_now, t_total, w, n)

    !Adds the marker weight to every flux surface crossed between two tetrahedra (outward +, inward -).
    !A marker leaving the domain at the outer boundary crosses the last surface; one leaving through the
    !inner hole is mirrored and does not cross anything.

    use gorilla_applets_types_mod, only: g, in
    use tetra_grid_settings_mod, only: grid_size

    integer, intent(in)                :: ind_tetr_old, ind_tetr_new, n
    real(dp), dimension(3), intent(in) :: x
    real(dp), intent(in)               :: t_now, t_total, w
    integer :: ns_old, ns_new, k, ibin, igroup

    if (.not.allocated(g%shell_of_prism)) return
    ns_old = g%shell_of_prism((ind_tetr_old-1)/3+1)
    if (ind_tetr_new.eq.-1) then
        if (x(1).lt.0.99_dp) return
        ns_new = grid_size(1)+1
    else
        ns_new = g%shell_of_prism((ind_tetr_new-1)/3+1)
    endif
    if (ns_new.eq.ns_old) return

    ibin = min(max(int(t_now/t_total*in%flux_n_time_bins) + 1, 1), in%flux_n_time_bins)
    igroup = mod(n-1, n_flux_groups) + 1
    if (ns_new.gt.ns_old) then
        do k = ns_old+1, ns_new
            flux_local(k, ibin, igroup) = flux_local(k, ibin, igroup) + w
        enddo
    else
        do k = ns_new+1, ns_old
            flux_local(k, ibin, igroup) = flux_local(k, ibin, igroup) - w
        enddo
    endif

end subroutine record_radial_crossing

subroutine record_shell_time(ind_tetr, t_mid, t_total, wt, n)

    !Adds weight * time spent (one pushing step) to the flux shell of the tetrahedron, in the time bin of the
    !step's midpoint (steps are much shorter than a bin).

    use gorilla_applets_types_mod, only: g, in

    integer, intent(in)  :: ind_tetr, n
    real(dp), intent(in) :: t_mid, t_total, wt
    integer :: ns, ibin, igroup

    if (.not.allocated(g%shell_of_prism)) return
    if (ind_tetr.le.0) return
    ns = g%shell_of_prism((ind_tetr-1)/3+1)
    ibin = min(max(int(t_mid/t_total*in%flux_n_time_bins) + 1, 1), in%flux_n_time_bins)
    igroup = mod(n-1, n_flux_groups) + 1
    shell_time_local(ns, ibin, igroup) = shell_time_local(ns, ibin, igroup) + wt

end subroutine record_shell_time

subroutine write_shell_density(species, j, n_particles, shell_time_total)

    !shell_density_species<species>_<j>.dat: per flux shell ns (s_ns..s_ns+1) and time bin, the mean density
    !in the bin, sum(w * dt) / N * n_groups / (bin width * shell volume) [cm^-3], per marker group (same
    !normalisation as the radial flux: the mean over the groups is the estimate).

    use gorilla_applets_types_mod, only: g, in, start, output
    use tetra_grid_settings_mod, only: grid_size

    integer, intent(in) :: species, j, n_particles
    real(dp), dimension(:,:,:), intent(in) :: shell_time_total
    integer :: ib, unit_dens, ns, ind_prism
    character(len=100) :: filename
    real(dp) :: dt_bin
    real(dp), dimension(:), allocatable :: shell_volume

    allocate(shell_volume(grid_size(1)))
    shell_volume = 0.0_dp
    do ind_prism = 1, size(g%shell_of_prism)
        ns = g%shell_of_prism(ind_prism)
        shell_volume(ns) = shell_volume(ns) + output%prism_volumes(ind_prism)
    enddo
    dt_bin = start%t(species)/in%flux_n_time_bins

    write(filename,'(a,i0,a,i0,a)') 'shell_density_species', species, '_', j, '.dat'
    open(newunit=unit_dens, file=trim(filename), status='replace')
    write(unit_dens,'(a,i0,a,i0,a,es16.8,a,i0)') '# n_bins ', in%flux_n_time_bins, ' n_groups ', n_flux_groups, &
        ' tracing_time[s] ', start%t(species), ' n_markers ', n_particles
    write(unit_dens,'(a)') '# ns s_inner s_outer bin t_start[s] t_end[s] density_per_group(1..n_groups) [cm^-3]'
    do ns = 1, grid_size(1)
        do ib = 1, in%flux_n_time_bins
            write(unit_dens,'(i5,2es20.12,i5,2es16.8,*(es20.11))') ns, g%s_vertices(ns), g%s_vertices(ns+1), ib, &
                dt_bin*(ib-1), dt_bin*ib, &
                shell_time_total(ns, ib, :)/n_particles*n_flux_groups/(dt_bin*max(shell_volume(ns), tiny(1.0_dp)))
        enddo
    enddo
    close(unit_dens)
    print*, 'shell density of species ', species, ' written to ', trim(filename)

end subroutine write_shell_density

subroutine write_radial_flux(species, j, n_particles, flux_total)

    !radial_flux_species<species>_<j>.dat: per flux surface k (s = g%s_vertices(k)) and time bin, the net
    !number of physical particles that crossed outward (sum of weights / number of markers), per marker group.
    !Divide by the bin width for the flux in particles/s.

    use gorilla_applets_types_mod, only: g, in, start, output
    use tetra_grid_settings_mod, only: grid_size

    integer, intent(in) :: species, j, n_particles
    real(dp), dimension(:,:,:), intent(in) :: flux_total
    integer :: k, ib, unit_flux, ns, ind_prism
    character(len=100) :: filename
    real(dp), dimension(:), allocatable :: shell_volume

    allocate(shell_volume(grid_size(1)))
    shell_volume = 0.0_dp
    do ind_prism = 1, size(g%shell_of_prism)
        ns = g%shell_of_prism(ind_prism)
        shell_volume(ns) = shell_volume(ns) + output%prism_volumes(ind_prism)
    enddo

    write(filename,'(a,i0,a,i0,a)') 'radial_flux_species', species, '_', j, '.dat'
    open(newunit=unit_flux, file=trim(filename), status='replace')
    write(unit_flux,'(a,i0,a,i0,a,es16.8,a,i0)') '# n_bins ', in%flux_n_time_bins, ' n_groups ', n_flux_groups, &
        ' tracing_time[s] ', start%t(species), ' n_markers ', n_particles
    write(unit_flux,'(a)') '# k s_k bin t_start[s] t_end[s] crossings_per_group(1..n_groups) [particles]'
    do k = 1, grid_size(1)+1
        do ib = 1, in%flux_n_time_bins
            write(unit_flux,'(i5,es20.12,i5,2es16.8,*(es20.11))') k, g%s_vertices(k), ib, &
                start%t(species)*(ib-1)/in%flux_n_time_bins, start%t(species)*ib/in%flux_n_time_bins, &
                flux_total(k, ib, :)/n_particles*n_flux_groups
        enddo
    enddo
    close(unit_flux)

    open(newunit=unit_flux, file='flux_shell_volumes.dat', status='replace')
    write(unit_flux,'(a)') '# ns s_inner s_outer volume[cm^3]'
    do ns = 1, grid_size(1)
        write(unit_flux,'(i5,3es20.12)') ns, g%s_vertices(ns), g%s_vertices(ns+1), shell_volume(ns)
    enddo
    close(unit_flux)
    print*, 'radial flux of species ', species, ' written to ', trim(filename)

end subroutine write_radial_flux

end module utils_scef_particle_pushing_mod
