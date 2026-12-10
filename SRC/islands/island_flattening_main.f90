! Full-f test-particle ensemble across a static magnetic island (grid_kind = 5).
!
! Markers of the GORILLA species (gorilla.inp ispecies) are loaded uniformly in
! volume on the annulus [rho_min, rho_max] x one toroidal wedge, with velocities
! from the local Maxwellian n0(r), T(r) and fixed weights w = n0(r0) [cm^-3].
! Each step dt: guiding-centre orbit (orbit_timestep_gorilla, with the island and
! E_r of the run inputs), then the test-particle Fokker-Planck operator (stost,
! iswmode) against D and electron backgrounds at the local n, T. A marker that
! leaves the mesh is re-drawn from F0 inside the buffer layer of that side.
! Output: time-windowed sums of w and w*E over (x = r - r_s, alpha = m theta + n phi),
! geometric theta, so the post-processing builds n(x, alpha) and T(x, alpha).
! Each marker owns its random stream (seeded from seed and marker index), so runs
! that differ only in the island use matched random numbers.
program island_flattening_main
    use, intrinsic :: iso_fortran_env, only: dp => real64, i8 => int64
    use omp_lib, only: omp_get_wtime
    use orbit_timestep_gorilla_mod, only: initialize_gorilla, orbit_timestep_gorilla
    use gorilla_settings_mod, only: load_gorilla_inp
    use tetra_grid_settings_mod, only: load_tetra_grid_inp, R0_analytic_circ, n_field_periods
    use tetra_physics_mod, only: particle_mass, particle_charge
    use constants, only: ev2erg, echarge, amp, ame, pi
    use collis_ions, only: collis_init, stost, nu_scale_factor
    use anomalous_transport_displacement_mod, only: anomalous_transport_displacement, displace_by_straight_line
    implicit none

    integer :: n_markers = 1000, seed = 12345, nx = 120, n_alpha = 16, n_windows = 20
    integer :: m_mode = 7, n_mode = -2000, iswmode = 1
    real(dp) :: dt = 1.0e-5_dp, t_total = 1.0e-2_dp, rho_min = 52.0_dp, rho_max = 66.0_dp
    real(dp) :: buffer_width = 1.0_dp, r_s = 58.5_dp, x_min = -6.0_dp, x_max = 6.0_dp
    logical :: collisions = .true.
    character(len=256) :: profile_dir = './profiles'
    ! Anomalous diffusion (opt-in): D(r) [cm^2/s] from d_profile_file (r_eff, D), scaled by
    ! d_scale. Adds the Ito drift dD/dr and the weight source dw/dt = -(1/r) d/dr(r D dn0/dr)
    ! that keeps n0 stationary without the island. Markers inside a buffer layer are
    ! re-drawn from F0 at buffer_rate [1/s].
    character(len=256) :: d_profile_file = ''
    real(dp) :: d_scale = 1.0_dp, buffer_rate = 0.0_dp, source_dr = 0.2_dp
    ! delta-f along the exact (island) orbits (opt-in): markers loaded like F0 (density
    ! proportional to n0(r)), delta-weights start at 0 and change only during the orbit
    ! step by -n_bar * Delta ln F0, F0 = n0(r) M(E; T(r)). Collisions and diffusion leave
    ! F0 stationary and do not change the weights; markers are treated as distributed
    ! like F0 (error O(delta f/F0)). n_bar = N_phys/V_load, so the raw estimator applies.
    ! deltaf_two_weight (opt-in): the markers evolve like f, so F0/g = n_bar - w and the
    ! exact orbit-step update is w <- n_bar - (n_bar - w) F0_new/F0_old (Hu & Krommes).
    ! The default first-order update -n_bar Delta ln F0 is biased by +n_bar eps^2/2,
    ! eps = ln(f/F0).
    logical :: deltaf = .false., deltaf_two_weight = .false.
    ! Potential columns (opt-in, needs deltaf): KIM background file (GK_BACKGROUND_V1). For
    ! each KIM radial Fourier mode p and unit amplitude Phi_p in {1, i}, a weight channel
    ! driven by the radial E x B velocity of the REAL field Re[Phi_p e^{i(k_p r + alpha_G)}],
    ! rdot = Re[-i c k_s Phi_p/B e^{i(...)}] (KIM's source convention), alpha_G = -(m theta + n phi):
    ! d(dw_c)/dt = -n_bar (A1 + A2 E/T) rdot_c, with KIM's A1, A2, T, k_s, B at the marker radius.
    ! Adiabatic charge is added in post-processing. Binary output flattening_phi.bin.
    character(len=256) :: kim_background_file = ''
    ! Opt-in: drive the potential channels by the island-modified distribution. Linearising
    ! the exact characteristics in Phi gives d(dw_c)/dt = -(n_bar - w) (A1 + A2 E/T) rdot_c,
    ! i.e. the factor (1 - W), W = w/n_bar, on the source (W = 0 recovers the default).
    logical :: phi_island_weight = .false.
    ! Opt-in (needs iswmode = 5 and kim_background_file): KIM's collision model 0. The
    ! Ornstein-Uhlenbeck step on v_par uses KIM's constant collision frequency nu(r)
    ! (background column 6) instead of GORILLA's velocity-dependent Coulomb rate.
    logical :: ou_kim_nu = .false.
    ! Opt-in (needs iswmode = 5, excludes ou_kim_nu): Maxwellian-preserving version of the
    ! OU step with GORILLA's velocity-dependent rate nu(v) = 4 dhh(v). The plain step relaxes
    ! to f_M/nu(v), not to f_M (stost, argument ou_maxwell).
    logical :: ou_maxwell = .false.
    ! Factor on all collision rates of stost (collis_ions: nu_scale_factor); 1 = unchanged.
    real(dp) :: nu_scale = 1.0_dp
    namelist /flattening_nml/ n_markers, seed, nx, n_alpha, n_windows, m_mode, n_mode, iswmode, &
        dt, t_total, rho_min, rho_max, buffer_width, r_s, x_min, x_max, collisions, profile_dir, &
        d_profile_file, d_scale, buffer_rate, source_dr, deltaf, kim_background_file, phi_island_weight, &
        ou_kim_nu, ou_maxwell, nu_scale, deltaf_two_weight

    real(dp), allocatable :: pr(:), pn(:), pte(:), pti(:), dr_(:), dd(:)
    logical :: diffusion = .false.
    real(dp) :: n_bar = 0, n0_max = 0
    logical :: phi_columns = .false.
    integer :: kim_M = 0, kim_N = 0, nc = 0
    real(dp) :: kim_L = 0
    real(dp), allocatable :: kbg(:,:), kwave(:)
    real(dp), allocatable :: hpw(:,:,:,:), hpj(:,:,:,:)
    integer, save :: n_redraw = 0
    !$omp threadprivate(n_redraw)
    integer :: nd
    real(dp), allocatable :: hw(:,:,:), he(:,:,:), hc(:,:,:), hj(:,:,:), hs(:,:,:)
    integer :: np_prof, ipert, iu, im, n_steps, steps_per_window
    integer(i8) :: lost_inner, lost_outer, coll_errors
    ! Per-thread accumulators. Internal procedures must not update the host arrays
    ! directly: host-associated variables are not privatized by an OpenMP reduction.
    type :: acc_t
        real(dp), allocatable :: w(:,:,:), e(:,:,:), c(:,:,:), j(:,:,:), s(:)
        real(dp), allocatable :: pw(:,:,:,:), pj(:,:,:,:)
        integer(i8) :: lost_inner = 0, lost_outer = 0, coll_errors = 0
    end type acc_t
    type(acc_t) :: acc
    real(dp) :: t_start, t_mesh, wedge

    open(newunit=iu, file='flattening.inp', status='old', action='read')
    read(iu, nml=flattening_nml)
    close(iu)
    open(newunit=iu, file='field_divB0.inp', status='old', action='read')
    read(iu, *) ipert
    close(iu)
    call load_profiles()
    if (len_trim(d_profile_file) > 0) call load_diffusion()

    t_start = omp_get_wtime()
    call load_tetra_grid_inp()
    call load_gorilla_inp()
    call initialize_gorilla(ipert_in=ipert)
    t_mesh = omp_get_wtime() - t_start
    wedge = 2*pi/n_field_periods
    if (rho_min < pr(1) .or. rho_max > pr(np_prof)) error stop 'annulus outside profile range'
    if (deltaf) call init_deltaf()
    if (len_trim(kim_background_file) > 0) then
        if (.not. deltaf) error stop 'potential columns need deltaf'
        call load_kim_background()
    end if
    if (ou_kim_nu .and. (iswmode /= 5 .or. .not. phi_columns)) &
        error stop 'ou_kim_nu needs iswmode = 5 and kim_background_file'
    if (ou_maxwell .and. (iswmode /= 5 .or. ou_kim_nu)) &
        error stop 'ou_maxwell needs iswmode = 5 and excludes ou_kim_nu'
    if (nu_scale <= 0) error stop 'nu_scale must be positive'
    nu_scale_factor = nu_scale

    n_steps = nint(t_total/dt)
    steps_per_window = max(1, n_steps/n_windows)
    n_windows = (n_steps + steps_per_window - 1)/steps_per_window
    allocate(hw(nx, n_alpha, 0:n_windows), he(nx, n_alpha, 0:n_windows), hc(nx, n_alpha, 0:n_windows))
    allocate(hj(nx, n_alpha, 0:n_windows), hs(1, 1, 0:n_windows))
    hw = 0; he = 0; hc = 0; hj = 0; hs = 0
    if (phi_columns) then
        allocate(hpw(nx, n_alpha, nc, 0:n_windows), hpj(nx, n_alpha, nc, 0:n_windows)); hpw = 0; hpj = 0
    end if
    lost_inner = 0; lost_outer = 0; coll_errors = 0

    t_start = omp_get_wtime()
    !$omp parallel private(acc)
    allocate(acc%w(nx, n_alpha, 0:n_windows), acc%e(nx, n_alpha, 0:n_windows), &
        acc%c(nx, n_alpha, 0:n_windows), acc%j(nx, n_alpha, 0:n_windows), acc%s(0:n_windows))
    acc%w = 0; acc%e = 0; acc%c = 0; acc%j = 0; acc%s = 0
    if (phi_columns) then
        allocate(acc%pw(nx, n_alpha, nc, 0:n_windows), acc%pj(nx, n_alpha, nc, 0:n_windows)); acc%pw = 0; acc%pj = 0
    end if
    acc%lost_inner = 0; acc%lost_outer = 0; acc%coll_errors = 0
    !$omp do schedule(dynamic, 4)
    do im = 1, n_markers
        call trace_marker(im, acc)
    end do
    !$omp end do
    !$omp critical (merge_accumulators)
    hw = hw + acc%w; he = he + acc%e; hc = hc + acc%c; hj = hj + acc%j; hs(1, 1, :) = hs(1, 1, :) + acc%s
    if (phi_columns) then
        hpw = hpw + acc%pw; hpj = hpj + acc%pj
    end if
    lost_inner = lost_inner + acc%lost_inner; lost_outer = lost_outer + acc%lost_outer
    coll_errors = coll_errors + acc%coll_errors
    !$omp end critical (merge_accumulators)
    !$omp end parallel
    call write_output(omp_get_wtime() - t_start)
    if (phi_columns) call write_phi_output()

contains

    subroutine trace_marker(imarker, acc)
        integer, intent(in) :: imarker
        type(acc_t), intent(inout) :: acc
        real(dp) :: x(3), vpar, vperp, w, t, r, lnf_before, w_before
        integer :: cell, face, istep, iwin, nr0
        real(dp), allocatable :: wp(:), src_b(:), src_a(:)
        logical :: initialized
        call seed_marker(imarker, 0)
        call draw_marker(rho_min, rho_max, x, vpar, vperp, w, cell, face, initialized)
        if (phi_columns) then
            allocate(wp(nc), src_b(nc), src_a(nc)); wp = 0
        end if
        call deposit(acc, x, vpar, vperp, w, 0)
        if (phi_columns) call deposit_phi(acc, x, vpar, wp, 0)
        t = 0
        do istep = 1, n_steps
            ! Re-seed from (seed, marker, step): runs that differ only in the island draw
            ! identical collision/diffusion/buffer random numbers at every step (pairing).
            call seed_marker(imarker, istep)
            if (deltaf) lnf_before = ln_f0(x, vpar, vperp)
            if (phi_columns) call phi_sources(x, vpar, vperp, src_b)
            nr0 = n_redraw
            call orbit_timestep_gorilla(x, vpar, vperp, dt, initialized, cell, face)
            w_before = w
            if (deltaf .and. cell /= -1) then
                if (deltaf_two_weight) then
                    w = n_bar - (n_bar - w)*exp(ln_f0(x, vpar, vperp) - lnf_before)
                else
                    w = w - n_bar*(ln_f0(x, vpar, vperp) - lnf_before)
                end if
            end if
            if (phi_columns .and. cell /= -1) then
                call phi_sources(x, vpar, vperp, src_a)
                if (phi_island_weight) then
                    wp = wp - dt*0.5_dp*((n_bar - w_before)*src_b + (n_bar - w)*src_a)
                else
                    wp = wp - n_bar*dt*0.5_dp*(src_b + src_a)
                end if
            end if
            if (cell == -1) then
                r = minor_radius(x)
                if (r < 0.5_dp*(rho_min + rho_max)) then
                    acc%lost_inner = acc%lost_inner + 1
                    call draw_marker(rho_min, rho_min + buffer_width, x, vpar, vperp, w, cell, face, initialized)
                else
                    acc%lost_outer = acc%lost_outer + 1
                    call draw_marker(rho_max - buffer_width, rho_max, x, vpar, vperp, w, cell, face, initialized)
                end if
            else
                if (collisions) call collide(acc, x, vpar, vperp)
                if (diffusion) call diffuse(acc, x, vpar, vperp, w, cell, face, initialized)
                if (buffer_rate > 0) call buffer_redraw(x, vpar, vperp, w, cell, face, initialized)
            end if
            t = t + dt
            iwin = (istep - 1)/steps_per_window + 1
            if (phi_columns .and. (n_redraw /= nr0 .or. cell == -1)) wp = 0
            call deposit(acc, x, vpar, vperp, w, iwin)
            if (phi_columns) call deposit_phi(acc, x, vpar, wp, iwin)
        end do
    end subroutine trace_marker

    subroutine diffuse(acc, x, vpar, vperp, w, cell, face, initialized)
        type(acc_t), intent(inout) :: acc
        ! Perpendicular random walk (existing mesh routine, reflecting at the mesh edges),
        ! Ito drift dD/dr along e_r, and the weight source that balances D in n0.
        real(dp), intent(inout) :: x(3), vpar, vperp, w
        integer, intent(inout) :: cell, face
        logical, intent(inout) :: initialized
        real(dp) :: r, dloc, ddr, e_r(3)
        r = minor_radius(x)
        dloc = d_scale*interp_d(r)
        ddr = d_scale*(interp_d(r + 0.5_dp*source_dr) - interp_d(r - 0.5_dp*source_dr))/source_dr
        if (.not. deltaf) w = w + dt*source(r)
        call anomalous_transport_displacement(x, cell, face, dt, vpar, vperp, d_local=dloc, &
            rho_bounds=[rho_min, rho_max], recover_lost=.false.)
        if (cell /= -1) then
            r = minor_radius(x)
            e_r = [(x(1) - R0_analytic_circ)/r, 0.0_dp, x(3)/r]
            call displace_by_straight_line(x, cell, face, ddr*dt*e_r, vpar, vperp, 1.0_dp, .false.)
        end if
        if (cell == -1) then
            r = minor_radius(x)
            if (r < 0.5_dp*(rho_min + rho_max)) then
                acc%lost_inner = acc%lost_inner + 1
                call draw_marker(rho_min, rho_min + buffer_width, x, vpar, vperp, w, cell, face, initialized)
            else
                acc%lost_outer = acc%lost_outer + 1
                call draw_marker(rho_max - buffer_width, rho_max, x, vpar, vperp, w, cell, face, initialized)
            end if
        end if
    end subroutine diffuse

    real(dp) function source(r) result(s)
        ! -(1/r) d/dr (r D dn0/dr), central differences over source_dr.
        real(dp), intent(in) :: r
        real(dp) :: h, fp, fm
        h = 0.5_dp*source_dr
        fp = (r + h)*d_scale*interp_d(r + h)*(interp(pn, r + 2*h) - interp(pn, r))/(2*h)
        fm = (r - h)*d_scale*interp_d(r - h)*(interp(pn, r) - interp(pn, r - 2*h))/(2*h)
        s = -(fp - fm)/(2*h)/r
    end function source

    subroutine buffer_redraw(x, vpar, vperp, w, cell, face, initialized)
        real(dp), intent(inout) :: x(3), vpar, vperp, w
        integer, intent(inout) :: cell, face
        logical, intent(inout) :: initialized
        real(dp) :: r, u
        r = minor_radius(x)
        if (r > rho_min + buffer_width .and. r < rho_max - buffer_width) return
        call random_number(u)
        if (u > 1 - exp(-buffer_rate*dt)) return
        if (r < 0.5_dp*(rho_min + rho_max)) then
            call draw_marker(rho_min, rho_min + buffer_width, x, vpar, vperp, w, cell, face, initialized)
        else
            call draw_marker(rho_max - buffer_width, rho_max, x, vpar, vperp, w, cell, face, initialized)
        end if
    end subroutine buffer_redraw

    real(dp) function interp_d(r) result(v)
        real(dp), intent(in) :: r
        integer :: lo, hi, mid
        lo = 1; hi = nd
        do while (hi - lo > 1)
            mid = (lo + hi)/2
            if (dr_(mid) > r) then
                hi = mid
            else
                lo = mid
            end if
        end do
        v = dd(lo) + (dd(hi) - dd(lo))*(r - dr_(lo))/(dr_(hi) - dr_(lo))
    end function interp_d

    subroutine load_diffusion()
        real(dp), allocatable :: a(:,:)
        call read_two(trim(d_profile_file), a)
        dr_ = a(:, 1); dd = a(:, 2); nd = size(dr_)
        if (rho_min - source_dr < dr_(1) .or. rho_max + source_dr > dr_(nd)) error stop 'D profile range'
        diffusion = .true.
    end subroutine load_diffusion

    subroutine collide(acc, x, vpar, vperp)
        type(acc_t), intent(inout) :: acc
        ! Full test-particle operator over dt; stost picks its own substeps.
        real(dp), intent(in) :: x(3)
        real(dp), intent(inout) :: vpar, vperp
        real(dp) :: r, dens, te, ti, e0, v0, z(5), tau_left, dtau, u(3)
        real(dp) :: efcolf(2), velrat(2), enrat(2), bg(13)
        integer :: ierr
        r = minor_radius(x)
        call background(r, dens, te, ti)
        e0 = 0.5_dp*particle_mass*(vpar**2 + vperp**2)/ev2erg
        call collis_init(particle_mass, particle_charge/echarge, [2*amp, ame], [1.0_dp, -1.0_dp], &
            [dens, dens], [ti, te], e0, v0, efcolf, velrat, enrat)
        z = [x(1), x(2), x(3), 1.0_dp, vpar/sqrt(vpar**2 + vperp**2)]
        tau_left = dt*v0
        if (ou_kim_nu) call kim_sample(r, bg)
        do while (tau_left > 0)
            call random_number(u)
            u(1) = sign(1.0_dp, u(1) - 0.5_dp)
            u(3) = sqrt(12.0_dp)*(u(3) - 0.5_dp)
            if (ou_kim_nu) then
                ! nu [1/s] -> code units (1/length): dtau = dt*v0 is a length
                call stost(efcolf, velrat, enrat, z, dtau, iswmode, ierr, tau_left, u, nu_override=bg(6)/v0)
            else if (ou_maxwell) then
                call stost(efcolf, velrat, enrat, z, dtau, iswmode, ierr, tau_left, u, ou_maxwell=.true.)
            else
                call stost(efcolf, velrat, enrat, z, dtau, iswmode, ierr, tau_left, u)
            end if
            if (ierr == 1) error stop 'stost: pitch outside [-1, 1]'
            if (ierr /= 0) acc%coll_errors = acc%coll_errors + 1
            tau_left = tau_left - dtau
        end do
        vpar = v0*z(4)*z(5)
        vperp = v0*z(4)*sqrt(max(0.0_dp, 1 - z(5)**2))
    end subroutine collide

    subroutine draw_marker(r_lo, r_hi, x, vpar, vperp, w, cell, face, initialized)
        ! Uniform in volume on [r_lo, r_hi] x wedge, local Maxwellian, w = n0(r).
        real(dp), intent(in) :: r_lo, r_hi
        real(dp), intent(out) :: x(3), vpar, vperp, w
        integer, intent(out) :: cell, face
        logical, intent(out) :: initialized
        real(dp) :: u(3), r, theta, dens, te, ti, ts, sig, g(3), ur
        integer :: k
        do k = 1, 100000
            call random_number(u)
            r = sqrt(r_lo**2 + u(1)*(r_hi**2 - r_lo**2))
            if (deltaf) then
                call random_number(ur)
                if (ur*n0_max > interp(pn, r)) cycle
            end if
            theta = 2*pi*u(2)
            x = [R0_analytic_circ + r*cos(theta), wedge*u(3), r*sin(theta)]
            call background(r, dens, te, ti)
            ts = merge(te, ti, particle_charge < 0)
            sig = sqrt(ts*ev2erg/particle_mass)
            call gauss3(g)
            vpar = sig*g(1)
            vperp = sig*sqrt(g(2)**2 + g(3)**2)
            w = merge(0.0_dp, dens, deltaf)
            initialized = .false.; cell = 0; face = 0
            call orbit_timestep_gorilla(x, vpar, vperp, 0.0_dp, initialized, cell, face)
            if (cell /= -1) then
                n_redraw = n_redraw + 1
                return
            end if
        end do
        error stop 'draw_marker: no point inside the mesh'
    end subroutine draw_marker

    subroutine deposit(acc, x, vpar, vperp, w, iwin)
        type(acc_t), intent(inout) :: acc
        real(dp), intent(in) :: x(3), vpar, vperp, w
        integer, intent(in) :: iwin
        real(dp) :: xr, alpha
        integer :: ix, ia
        xr = minor_radius(x) - r_s
        acc%s(iwin) = acc%s(iwin) + 1
        if (xr < x_min .or. xr >= x_max) return
        ix = min(nx, 1 + int((xr - x_min)/(x_max - x_min)*nx))
        alpha = m_mode*atan2(x(3), x(1) - R0_analytic_circ) + n_mode*x(2)
        alpha = modulo(alpha, 2*pi)
        ia = min(n_alpha, 1 + int(alpha/(2*pi)*n_alpha))
        acc%w(ix, ia, iwin) = acc%w(ix, ia, iwin) + w
        acc%c(ix, ia, iwin) = acc%c(ix, ia, iwin) + 1
        acc%j(ix, ia, iwin) = acc%j(ix, ia, iwin) + w*vpar
        acc%e(ix, ia, iwin) = acc%e(ix, ia, iwin) + w*0.5_dp*particle_mass*(vpar**2 + vperp**2)/ev2erg
    end subroutine deposit

    subroutine init_deltaf()
        ! n_bar = int n0 dV / V_load over the annulus (cylinder limit), n0_max for rejection.
        integer, parameter :: nq = 4000
        integer :: k
        real(dp) :: r, num, den
        num = 0; den = 0; n0_max = 0
        do k = 1, nq
            r = rho_min + (k - 0.5_dp)*(rho_max - rho_min)/nq
            num = num + interp(pn, r)*r; den = den + r
            n0_max = max(n0_max, interp(pn, r))
        end do
        n_bar = num/den
        n0_max = 1.0001_dp*n0_max
    end subroutine init_deltaf

    real(dp) function ln_f0(x, vpar, vperp) result(lf)
        real(dp), intent(in) :: x(3), vpar, vperp
        real(dp) :: r, dens, te, ti, ts, e
        r = minor_radius(x)
        call background(r, dens, te, ti)
        ts = merge(te, ti, particle_charge < 0)
        e = 0.5_dp*particle_mass*(vpar**2 + vperp**2)/ev2erg
        lf = log(dens) - 1.5_dp*log(ts) - e/ts
    end function ln_f0

    subroutine load_kim_background()
        integer :: u, mm, nn, j
        character(len=64) :: header
        real(dp) :: rm_k, cl
        open(newunit=u, file=trim(kim_background_file), status='old', action='read')
        read(u, '(a)') header
        if (trim(header) /= 'GK_BACKGROUND_V1') error stop 'kim_background_file: wrong format'
        read(u, *) kim_M, kim_N
        read(u, *) kim_L, rm_k, cl
        allocate(kbg(kim_N, 13))
        do j = 1, kim_N
            read(u, *) kbg(j, :)
        end do
        close(u)
        nc = 2*(2*kim_M + 1)
        allocate(kwave(2*kim_M + 1))
        kwave = 2*pi*real([(j - kim_M - 1, j = 1, 2*kim_M + 1)], dp)/kim_L
        phi_columns = .true.
        print *, 'potential columns: M=', kim_M, ' N=', kim_N, ' L=', kim_L, ' channels=', nc
        if (.false.) print *, mm, nn
    end subroutine load_kim_background

    subroutine kim_sample(r, bg)
        ! Periodic linear interpolation of the KIM background (as in the orbit provider).
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bg(13)
        real(dp) :: idx, f
        integer :: lo, hi
        idx = modulo(r - kbg(1, 1), kim_L)*kim_N/kim_L
        lo = floor(idx) + 1; hi = mod(lo, kim_N) + 1; f = idx - floor(idx)
        bg = (1 - f)*kbg(lo, :) + f*kbg(hi, :)
    end subroutine kim_sample

    subroutine phi_sources(x, vpar, vperp, src)
        ! src_c = (A1 + A2 E/T) * Re[ u_c (-i c k_s / B) e^{i(k_p r + alpha_G)} ], u_c in {1, i}.
        real(dp), intent(in) :: x(3), vpar, vperp
        real(dp), intent(out) :: src(:)
        real(dp), parameter :: c_light = 29979245800.0_dp
        complex(dp), parameter :: ii = (0.0_dp, 1.0_dp)
        real(dp) :: r, bg(13), e_ev, fac, alpha_g
        complex(dp) :: base, z
        integer :: p
        r = minor_radius(x)
        call kim_sample(r, bg)
        e_ev = 0.5_dp*particle_mass*(vpar**2 + vperp**2)/ev2erg
        fac = bg(9) + bg(10)*e_ev/bg(12)
        alpha_g = -(m_mode*atan2(x(3), x(1) - R0_analytic_circ) + n_mode*x(2))
        base = -ii*c_light*bg(2)/bg(13)*fac
        do p = 1, 2*kim_M + 1
            z = base*exp(ii*(kwave(p)*r + alpha_g))
            src(2*p - 1) = real(z, dp)
            src(2*p) = real(ii*z, dp)
        end do
    end subroutine phi_sources

    subroutine deposit_phi(acc, x, vpar, wp, iwin)
        type(acc_t), intent(inout) :: acc
        real(dp), intent(in) :: x(3), vpar, wp(:)
        integer, intent(in) :: iwin
        real(dp) :: xr, alpha
        integer :: ix, ia
        xr = minor_radius(x) - r_s
        if (xr < x_min .or. xr >= x_max) return
        ix = min(nx, 1 + int((xr - x_min)/(x_max - x_min)*nx))
        alpha = modulo(m_mode*atan2(x(3), x(1) - R0_analytic_circ) + n_mode*x(2), 2*pi)
        ia = min(n_alpha, 1 + int(alpha/(2*pi)*n_alpha))
        acc%pw(ix, ia, :, iwin) = acc%pw(ix, ia, :, iwin) + wp
        acc%pj(ix, ia, :, iwin) = acc%pj(ix, ia, :, iwin) + wp*vpar
    end subroutine deposit_phi

    subroutine write_phi_output()
        ! Stream binary: int32 nx, n_alpha, n_windows, nc, kim_M; then real64 kim_L, then
        ! hpw(nx,n_alpha,nc,0:n_windows) and hpj (Fortran order). Channel 2p-1: Phi_p = 1,
        ! channel 2p: Phi_p = i, p = 1..2M+1 <-> k = 2 pi (p - M - 1)/L.
        integer :: u
        open(newunit=u, file='flattening_phi.bin', status='new', access='stream', form='unformatted')
        write(u) int(nx, 4), int(n_alpha, 4), int(n_windows, 4), int(nc, 4), int(kim_M, 4)
        write(u) kim_L
        write(u) hpw
        write(u) hpj
        close(u)
    end subroutine write_phi_output

    real(dp) function minor_radius(x) result(r)
        real(dp), intent(in) :: x(3)
        r = sqrt((x(1) - R0_analytic_circ)**2 + x(3)**2)
    end function minor_radius

    subroutine background(r, dens, te, ti)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: dens, te, ti
        dens = interp(pn, r); te = interp(pte, r); ti = interp(pti, r)
    end subroutine background

    real(dp) function interp(y, r) result(v)
        real(dp), intent(in) :: y(:), r
        integer :: lo, hi, mid
        lo = 1; hi = np_prof
        do while (hi - lo > 1)
            mid = (lo + hi)/2
            if (pr(mid) > r) then
                hi = mid
            else
                lo = mid
            end if
        end do
        v = y(lo) + (y(hi) - y(lo))*(r - pr(lo))/(pr(hi) - pr(lo))
    end function interp

    subroutine gauss3(g)
        real(dp), intent(out) :: g(3)
        real(dp) :: u(4)
        call random_number(u)
        u(1) = max(u(1), tiny(1.0_dp)); u(3) = max(u(3), tiny(1.0_dp))
        g(1) = sqrt(-2*log(u(1)))*cos(2*pi*u(2))
        g(2) = sqrt(-2*log(u(1)))*sin(2*pi*u(2))
        g(3) = sqrt(-2*log(u(3)))*cos(2*pi*u(4))
    end subroutine gauss3

    subroutine seed_marker(imarker, istep)
        ! Thread-local gfortran PRNG; state set from (seed, marker, step) by a Park-Miller
        ! chain. marker*100003 + step is unique for step < 100003 (and markers < 21474).
        integer, intent(in) :: imarker, istep
        integer :: n, k
        integer, allocatable :: s(:)
        integer(i8) :: state
        call random_seed(size=n)
        allocate(s(n))
        if (istep >= 100003 .or. imarker >= 21474) error stop 'seed_marker: index exceeds the unique range'
        state = modulo(int(seed, i8)*1000003_i8 + int(imarker, i8)*100003_i8 + int(istep, i8), &
            2147483646_i8) + 1
        do k = 1, n
            state = modulo(state*48271_i8, 2147483647_i8)
            s(k) = int(state)
        end do
        call random_seed(put=s)
    end subroutine seed_marker

    subroutine load_profiles()
        real(dp), allocatable :: a(:,:)
        call read_two(trim(profile_dir)//'/n.dat', a); pr = a(:, 1); pn = a(:, 2)
        call read_two(trim(profile_dir)//'/Te.dat', a)
        if (any(abs(a(:, 1) - pr) > 1e-9_dp)) error stop 'Te grid differs from n grid'
        pte = a(:, 2)
        call read_two(trim(profile_dir)//'/Ti.dat', a)
        if (any(abs(a(:, 1) - pr) > 1e-9_dp)) error stop 'Ti grid differs from n grid'
        pti = a(:, 2)
        np_prof = size(pr)
    end subroutine load_profiles

    subroutine read_two(path, a)
        character(*), intent(in) :: path
        real(dp), allocatable, intent(out) :: a(:,:)
        integer :: u, ios, n, k
        real(dp) :: row(2)
        open(newunit=u, file=path, status='old', action='read')
        n = 0
        do
            read(u, *, iostat=ios) row
            if (ios /= 0) exit
            n = n + 1
        end do
        rewind(u)
        allocate(a(n, 2))
        do k = 1, n
            read(u, *) a(k, :)
        end do
        close(u)
    end subroutine read_two

    subroutine write_output(seconds)
        real(dp), intent(in) :: seconds
        integer :: u, iw, ix
        open(newunit=u, file='flattening_hist.dat', status='new')
        write(u, '(a)') '# ISLAND_FLATTENING_V4 (deltaf=' // merge('T', 'F', deltaf) // ', two_weight=' // merge('T', 'F', deltaf_two_weight) // '): nx n_alpha n_windows steps_per_window n_markers'
        write(u, '(5i12)') nx, n_alpha, n_windows, steps_per_window, n_markers
        write(u, '(a)') '# x_min x_max r_s rho_min rho_max dt R0 wedge particle_mass particle_charge'
        write(u, '(10es26.17e3)') x_min, x_max, r_s, rho_min, rho_max, dt, R0_analytic_circ, wedge, &
            particle_mass, particle_charge
        write(u, '(a)') '# per window (0 = loading): samples; then nx rows each of n_alpha sum(w), sum(w*E[eV]), marker count, sum(w*v_par[cm/s])'
        do iw = 0, n_windows
            write(u, '(es26.17e3)') hs(1, 1, iw)
            do ix = 1, nx
                write(u, '(*(es26.17e3))') hw(ix, :, iw)
            end do
            do ix = 1, nx
                write(u, '(*(es26.17e3))') he(ix, :, iw)
            end do
            do ix = 1, nx
                write(u, '(*(es26.17e3))') hc(ix, :, iw)
            end do
            do ix = 1, nx
                write(u, '(*(es26.17e3))') hj(ix, :, iw)
            end do
        end do
        close(u)
        open(newunit=u, file='flattening_summary.dat', status='new')
        write(u, '(a,i0)') 'ipert ', ipert
        write(u, '(a,i0)') 'lost_inner ', lost_inner
        write(u, '(a,i0)') 'lost_outer ', lost_outer
        write(u, '(a,i0)') 'collision_step_flags ', coll_errors
        write(u, '(a,es24.16)') 'mesh_seconds ', t_mesh
        write(u, '(a,es24.16)') 'trace_seconds ', seconds
        close(u)
    end subroutine write_output

end program island_flattening_main
