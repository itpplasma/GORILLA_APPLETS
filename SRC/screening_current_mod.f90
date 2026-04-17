!
! screening_current_mod.f90
!
! Option 14: delta-f Monte Carlo computation of the parallel screening
! current density j_parallel in response to a prescribed magnetic
! perturbation delta_B_psi for a single (m,n) Fourier harmonic.
!
! Physics: Albert et al. 2016, J. Phys. Conf. Ser. 775, 012001, Eq. 3-6.
!
! The test-particle weight evolves along guiding-center orbits as:
!
!   w_dot = -v_par * (delta_B_psi / B_0) * (A1 + A2 * m_alpha * v^2 / (2*T_alpha))
!
!   A1 = d(ln n)/ds + (e_alpha/T_alpha) * d(Phi_0)/ds - (3/2) * d(ln T_alpha)/ds
!   A2 = d(ln T_alpha)/ds
!
! The screening current is obtained from the flux-surface average of
! v_par * w over the Monte Carlo ensemble, binned radially.
!
module screening_current_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: calc_screening_current

contains

subroutine calc_screening_current

    use orbit_timestep_gorilla_mod, only: initialize_gorilla, orbit_timestep_gorilla
    use tetra_physics_mod, only: tetra_physics, particle_mass, particle_charge, &
                                  mag_axis_R0, mag_axis_Z0
    use gorilla_settings_mod, only: ispecies, coord_system
    use gorilla_applets_settings_mod, only: i_option
    use field_mod, only: ipert
    use constants, only: ev2erg, pi, echarge, amp, ame
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    use profile_data_mod, only: load_profiles, eval_profiles, profile_values_t
    use perturbation_field_mod, only: load_perturbation_field, eval_delta_B_psi

    ! --- Configuration parameters (read from namelist) ---
    integer  :: m_mode, n_mode
    integer  :: n_particles
    integer  :: n_time_steps
    integer  :: n_radial_bins
    real(dp) :: t_correlation      ! total tracing time per particle [s]
    real(dp) :: energy_eV          ! particle kinetic energy [eV]
    real(dp) :: s_min_bin, s_max_bin
    character(len=512) :: profile_dir
    character(len=512) :: delta_B_file
    character(len=512) :: equil_mapping_file
    character(len=512) :: output_file
    integer  :: seed_option
    logical  :: boole_collisions

    ! --- Local variables ---
    integer  :: p, i, ibin, ios, inp_unit
    real(dp) :: dt                  ! time step per integration step [s]
    real(dp) :: ds_bin              ! radial bin width in s
    real(dp), dimension(3) :: x     ! position (s, theta, phi)
    real(dp) :: vpar, vperp, v, v2
    real(dp) :: t_remain
    integer  :: ind_tetr, iface
    logical  :: boole_initialized

    ! Weight and accumulation
    real(dp) :: weight              ! particle weight w
    real(dp) :: w_dot               ! time derivative of weight
    real(dp) :: s_val, theta_val, phi_val
    real(dp) :: bmod_local          ! |B| at particle position [Gauss]
    real(dp) :: dB_psi              ! delta_B_psi at particle position [Gauss]
    type(profile_values_t) :: pv    ! profile values at particle position

    ! Thermodynamic drive terms
    real(dp) :: A1, A2
    real(dp) :: T_alpha, e_alpha, m_alpha

    ! Radial bins for j_parallel accumulation
    real(dp), allocatable :: jpar_re(:), jpar_im(:)    ! (m,n) Fourier component
    real(dp), allocatable :: bin_count(:)               ! normalisation
    real(dp), allocatable :: s_bin_centers(:)

    ! Per-thread accumulators
    real(dp), allocatable :: jpar_re_thread(:), jpar_im_thread(:)
    real(dp), allocatable :: bin_count_thread(:)
    ! delta-f accumulator (weight without v_par factor)
    real(dp), allocatable :: df_re(:), df_re_thread(:)

    ! Particle initialisation
    real(dp) :: s_start, pitch, rand_s, rand_pitch, rand_theta, rand_phi
    real(dp) :: phase
    real(dp) :: r_minor, R_pos, Z_pos  ! for cylindrical coordinate handling

    ! Counters
    integer :: n_lost, kpart

    ! ============================================================
    ! Read input namelist
    ! ============================================================
    NAMELIST /screening_current_nml/ m_mode, n_mode, n_particles, n_time_steps, &
        t_correlation, energy_eV, n_radial_bins, s_min_bin, s_max_bin, &
        profile_dir, delta_B_file, equil_mapping_file, output_file, &
        seed_option, boole_collisions

    ! Defaults
    m_mode = 6
    n_mode = 2
    n_particles = 10000
    n_time_steps = 1000
    t_correlation = 1.0d-4
    energy_eV = 100.0_dp
    n_radial_bins = 100
    s_min_bin = 0.0_dp
    s_max_bin = 1.0_dp
    profile_dir = './profiles'
    delta_B_file = './delta_B_psi.dat'
    equil_mapping_file = './equil_r_q_psi.dat'
    output_file = './jpar_screening.dat'
    seed_option = 1
    boole_collisions = .false.

    open(newunit=inp_unit, file='screening_current.inp', status='old', iostat=ios)
    if (ios /= 0) then
        print *, 'WARNING: screening_current.inp not found, using defaults'
    else
        read(inp_unit, nml=screening_current_nml)
        close(inp_unit)
    end if

    print *, ''
    print *, '=========================================================='
    print *, ' Screening current calculation (delta-f Monte Carlo)'
    print *, '=========================================================='
    print *, '  Mode: m = ', m_mode, ', n = ', n_mode
    print *, '  Particles:    ', n_particles
    print *, '  Time steps:   ', n_time_steps
    print *, '  t_correlation:', t_correlation, ' s'
    print *, '  Energy:       ', energy_eV, ' eV'
    print *, '  Radial bins:  ', n_radial_bins
    print *, ''

    dt = t_correlation / real(n_time_steps, dp)

    ! ============================================================
    ! Initialize GORILLA
    ! ============================================================
    ipert = 0  ! no built-in perturbation
    call initialize_gorilla(i_option, ipert)

    ! Species properties (CGS)
    if (ispecies == 1) then
        m_alpha = ame        ! electron mass [g]
        e_alpha = -echarge   ! electron charge [statC]
    else
        m_alpha = amp        ! proton mass [g] (approximate for deuterium: 2*amp)
        if (ispecies == 2) m_alpha = 2.0_dp * amp
        e_alpha = echarge    ! ion charge [statC]
    end if

    ! ============================================================
    ! Load profiles and perturbation field
    ! ============================================================
    call load_profiles(trim(profile_dir), trim(equil_mapping_file))
    call load_perturbation_field(trim(delta_B_file), trim(equil_mapping_file), m_mode, n_mode)

    ! ============================================================
    ! Set up radial bins
    ! ============================================================
    ds_bin = (s_max_bin - s_min_bin) / real(n_radial_bins, dp)
    allocate(jpar_re(n_radial_bins), jpar_im(n_radial_bins), bin_count(n_radial_bins))
    allocate(df_re(n_radial_bins))
    allocate(s_bin_centers(n_radial_bins))
    jpar_re = 0.0_dp
    jpar_im = 0.0_dp
    bin_count = 0.0_dp
    df_re = 0.0_dp
    do i = 1, n_radial_bins
        s_bin_centers(i) = s_min_bin + (real(i, dp) - 0.5_dp) * ds_bin
    end do

    ! ============================================================
    ! Seed random number generator
    ! ============================================================
    if (seed_option == 1) then
        call random_seed()
    end if

    ! ============================================================
    ! Main Monte Carlo loop
    ! ============================================================
    n_lost = 0
    kpart = 0

    v = sqrt(2.0_dp * energy_eV * ev2erg / m_alpha)  ! particle speed [cm/s]
    v2 = v**2

    print *, '  Particle speed: ', v, ' cm/s'
    print *, '  dt = ', dt, ' s'
    print *, ''
    print *, '  Starting particle loop...'

    !$OMP PARALLEL DEFAULT(SHARED) &
    !$OMP& PRIVATE(p, i, ibin, x, vpar, vperp, ind_tetr, iface, boole_initialized, &
    !$OMP&         t_remain, weight, w_dot, s_val, theta_val, phi_val, &
    !$OMP&         bmod_local, dB_psi, pv, A1, A2, T_alpha, phase, pitch, &
    !$OMP&         rand_s, rand_pitch, rand_theta, rand_phi, &
    !$OMP&         jpar_re_thread, jpar_im_thread, bin_count_thread, df_re_thread)

    ! Per-thread accumulators
    allocate(jpar_re_thread(n_radial_bins), jpar_im_thread(n_radial_bins))
    allocate(bin_count_thread(n_radial_bins))
    allocate(df_re_thread(n_radial_bins))
    jpar_re_thread = 0.0_dp
    jpar_im_thread = 0.0_dp
    bin_count_thread = 0.0_dp
    df_re_thread = 0.0_dp

    !$OMP DO SCHEDULE(dynamic, 10)
    do p = 1, n_particles

        !$OMP ATOMIC UPDATE
        kpart = kpart + 1

        if (mod(kpart, max(n_particles/10, 1)) == 0) then
            print *, '  Progress: ', kpart, ' / ', n_particles
        end if

        ! --- Initialize particle ---
        call random_number(rand_s)
        call random_number(rand_pitch)
        call random_number(rand_theta)
        call random_number(rand_phi)

        ! Uniform in s between s_min_bin and s_max_bin
        s_start = s_min_bin + rand_s * (s_max_bin - s_min_bin)

        if (coord_system == 2) then
            ! (s, theta, phi) coordinates
            x(1) = s_start
            x(2) = rand_theta * 2.0_dp * pi  ! theta in [0, 2*pi)
            x(3) = rand_phi * 2.0_dp * pi    ! phi in [0, 2*pi)
        else
            ! (R, phi, Z) coordinates: place particle at (R0+r*cos(theta), phi, r*sin(theta))
            ! r_minor from s: s = (r/a)^2 approximately, so r = a*sqrt(s)
            ! Use mag_axis_R0 and approximate a from equilibrium extent
            r_minor = sqrt(s_start) * 50.0_dp  ! approximate a = 50 cm for this test case
            x(1) = mag_axis_R0 + r_minor * cos(rand_theta * 2.0_dp * pi)  ! R [cm]
            x(2) = rand_phi * 2.0_dp * pi                                  ! phi
            x(3) = mag_axis_Z0 + r_minor * sin(rand_theta * 2.0_dp * pi)  ! Z [cm]
        end if

        ! Isotropic pitch angle: pitch = v_par/v uniform in [-1, 1]
        pitch = 2.0_dp * rand_pitch - 1.0_dp
        vpar = pitch * v
        vperp = sqrt(v2 - vpar**2)

        boole_initialized = .false.
        ind_tetr = -1
        iface = -1
        weight = 0.0_dp

        ! --- Time-stepping loop ---
        ! Following the existing applet pattern: at each orbit step,
        ! deposit the current weight * v_par into the spatial grid
        ! (radial bin + toroidal Fourier projection).
        ! The weight evolves via the delta-f source term.
        do i = 1, n_time_steps

            ! Advance orbit one time step
            call orbit_timestep_gorilla(x, vpar, vperp, dt, boole_initialized, &
                                        ind_tetr, iface, t_remain)

            ! Check if particle was lost
            if (ind_tetr == -1) then
                !$OMP ATOMIC UPDATE
                n_lost = n_lost + 1
                exit
            end if

            ! --- Current position along orbit ---
            if (coord_system == 2) then
                s_val     = x(1)
                theta_val = x(2)
                phi_val   = x(3)
            else
                R_pos = x(1)
                phi_val = x(2)
                Z_pos = x(3)
                r_minor = sqrt((R_pos - mag_axis_R0)**2 + (Z_pos - mag_axis_Z0)**2)
                theta_val = atan2(Z_pos - mag_axis_Z0, R_pos - mag_axis_R0)
                s_val = (r_minor / 50.0_dp)**2
                s_val = max(0.0_dp, min(1.0_dp, s_val))
            end if

            ! --- Get B_0 at current tetrahedron ---
            bmod_local = tetra_physics(ind_tetr)%bmod1

            ! --- Evaluate profiles at current s ---
            call eval_profiles(s_val, pv)

            ! --- Evaluate perturbation field ---
            call eval_delta_B_psi(s_val, theta_val, phi_val, dB_psi)

            ! --- Compute weight source (Eq. 4-5, Albert 2016) ---
            if (ispecies == 1) then
                T_alpha = pv%Te * ev2erg
                A1 = pv%dlnn_ds + (e_alpha / T_alpha) * pv%dPhi0_ds &
                     - 1.5_dp * pv%dlnTe_ds
                A2 = pv%dlnTe_ds
            else
                T_alpha = pv%Ti * ev2erg
                A1 = pv%dlnn_ds + (e_alpha / T_alpha) * pv%dPhi0_ds &
                     - 1.5_dp * pv%dlnTi_ds
                A2 = pv%dlnTi_ds
            end if

            w_dot = -vpar * (dB_psi / bmod_local) * &
                    (A1 + A2 * m_alpha * v2 / (2.0_dp * T_alpha))

            ! Accumulate weight along orbit (time integral of source)
            weight = weight + w_dot * dt

            ! --- Deposit into spatial grid at CURRENT position ---
            ! Like the existing applet: deposit weight * v_par * dt
            ! at each step along the orbit, with Fourier projection
            ! exp(-i*(m*theta + n*phi)) for the (m,n) harmonic.
            ibin = int((s_val - s_min_bin) / ds_bin) + 1
            if (ibin >= 1 .and. ibin <= n_radial_bins) then
                phase = real(m_mode, dp) * theta_val + real(n_mode, dp) * phi_val
                jpar_re_thread(ibin) = jpar_re_thread(ibin) &
                    + weight * vpar * cos(phase) * dt
                jpar_im_thread(ibin) = jpar_im_thread(ibin) &
                    - weight * vpar * sin(phase) * dt
                df_re_thread(ibin) = df_re_thread(ibin) &
                    + weight * cos(phase) * dt
                bin_count_thread(ibin) = bin_count_thread(ibin) + dt
            end if

        end do  ! time steps

    end do  ! particles
    !$OMP END DO

    ! Reduce thread-local accumulators
    !$OMP CRITICAL
    jpar_re = jpar_re + jpar_re_thread
    jpar_im = jpar_im + jpar_im_thread
    df_re = df_re + df_re_thread
    bin_count = bin_count + bin_count_thread
    !$OMP END CRITICAL

    deallocate(jpar_re_thread, jpar_im_thread, bin_count_thread, df_re_thread)

    !$OMP END PARALLEL

    ! ============================================================
    ! Normalise and output
    ! ============================================================
    print *, ''
    print *, '  Particles lost: ', n_lost, ' / ', n_particles

    ! Normalise: divide by bin count (time-averaged flux-surface average)
    do i = 1, n_radial_bins
        if (bin_count(i) > 0.0_dp) then
            jpar_re(i) = jpar_re(i) / bin_count(i)
            jpar_im(i) = jpar_im(i) / bin_count(i)
            df_re(i) = df_re(i) / bin_count(i)
        end if
    end do

    ! Write output
    open(newunit=inp_unit, file=trim(output_file), status='replace')
    write(inp_unit, '(A)') '# Screening current j_parallel (m,n) Fourier component'
    write(inp_unit, '(A,I4,A,I4)') '# m = ', m_mode, ', n = ', n_mode
    write(inp_unit, '(A,I8,A,I8,A,ES12.4)') '# n_particles = ', n_particles, &
        ', n_time_steps = ', n_time_steps, ', t_corr = ', t_correlation
    write(inp_unit, '(A)') '# s_center    Re(j_par)    Im(j_par)    |j_par|    bin_count    delta_f'
    do i = 1, n_radial_bins
        write(inp_unit, '(6ES16.8)') s_bin_centers(i), jpar_re(i), jpar_im(i), &
            sqrt(jpar_re(i)**2 + jpar_im(i)**2), bin_count(i), df_re(i)
    end do
    close(inp_unit)

    print *, '  Output written to: ', trim(output_file)
    print *, ''
    print *, '=========================================================='
    print *, ' Screening current calculation complete'
    print *, '=========================================================='

    deallocate(jpar_re, jpar_im, bin_count, s_bin_centers, df_re)

end subroutine calc_screening_current

end module screening_current_mod
