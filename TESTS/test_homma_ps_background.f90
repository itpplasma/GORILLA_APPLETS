program test_homma_ps_background

! homma_ps_background (Homma et al. 2016, Eqs. 12, 16, 17) in the analytic
! circular tokamak of GORILLA (field_analytic_circ_mod): B_phi = B0 R0/R,
! B_pol = B0/(R q(r)) (-Z, 0, R - R0), q = q0 + q1 (r/a)^2, flux surfaces
! r = const, <B^2> = B0^2 (R0^2 + r^2/q^2)/(R0 sqrt(R0^2 - r^2)) exactly,
! with profiles n(r), T(r). Checks:
!   1. div(n u) = 0, u = diamagnetic + Pfirsch-Schlueter flow (the diamagnetic
!      flow alone is not divergence-free: its divergence is checked to be large)
!   2. div(q_wedge + q_par) = 0, q_wedge = (5 p c/(2 e B^2)) B x grad T
!   3. <B.u> = 0 and <B.q_par> = 0 (flux-surface average, weight R dtheta)
!   4. large aspect ratio: u_par and q_par against Homma 2016 Eqs. 28, 29,
!      u_par = 2 q c p' cos(theta)/(n e B), q_par = 5 n T q c T' cos(theta)/(e B)
! Gaussian units (k_lorentz = 1/c). The command-line argument is ignored.

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use homma_collision_mod, only: homma_units_t, homma_background_t, homma_ps_background

    implicit none

    real(dp), parameter :: pi = 3.14159265358979323846_dp
    real(dp), parameter :: c_light = 2.99792458e10_dp, e_charge = 4.80320471e-10_dp
    real(dp), parameter :: a = 50.0_dp, b0 = 2.0e4_dp, q0 = 1.1_dp, q1 = 2.0_dp
    real(dp), parameter :: n0 = 1.0e14_dp, t0 = 100.0_dp*1.602176634e-12_dp
    type(homma_units_t) :: units
    real(dp) :: r0, rho, theta, err, scale, worst_n, worst_q, worst_avg, worst_28, worst_29, ref_div
    real(dp) :: flow(3), q_par(3), b(3), x(2), sum_u, sum_q, sum_w, max_u, max_q, ratio
    integer :: i, j, k
    logical :: all_passed

    units%k_coulomb = 1.0_dp
    units%k_lorentz = 1.0_dp/c_light
    all_passed = .true.

    ! 1, 2: divergence at points on three surfaces
    r0 = 170.0_dp
    worst_n = 0.0_dp
    worst_q = 0.0_dp
    ref_div = huge(1.0_dp)
    do i = 1, 3
        rho = 10.0_dp + 15.0_dp*real(i - 1, dp)
        do j = 0, 6
            theta = 0.3_dp + 2.0_dp*pi*real(j, dp)/7.0_dp
            x = [r0 + rho*cos(theta), rho*sin(theta)]
            call divergences(x, .true., err, scale)
            worst_n = max(worst_n, err/scale)
            call divergences_heat(x, err, scale)
            worst_q = max(worst_q, err/scale)
            if (abs(cos(theta)) > 0.5_dp) then
                call divergences(x, .false., err, scale)
                ref_div = min(ref_div, err/scale)
            end if
        end do
    end do
    call check(worst_n < 1.0e-6_dp, 'div(n u) = 0', worst_n)
    call check(worst_q < 1.0e-6_dp, 'div(q_wedge + q_par) = 0', worst_q)
    call check(ref_div > 1.0e-2_dp, 'diamagnetic flow alone has div(n u) /= 0', ref_div)

    ! 3: flux-surface averages
    worst_avg = 0.0_dp
    do i = 1, 3
        rho = 10.0_dp + 15.0_dp*real(i - 1, dp)
        sum_u = 0.0_dp
        sum_q = 0.0_dp
        sum_w = 0.0_dp
        max_u = 0.0_dp
        max_q = 0.0_dp
        do k = 0, 255
            theta = 2.0_dp*pi*real(k, dp)/256.0_dp
            x = [r0 + rho*cos(theta), rho*sin(theta)]
            call background_at(x, r0, .true., flow, q_par, b)
            sum_u = sum_u + dot_product(b, flow)*x(1)
            sum_q = sum_q + dot_product(b, q_par)*x(1)
            sum_w = sum_w + x(1)
            max_u = max(max_u, abs(dot_product(b, flow)))
            max_q = max(max_q, abs(dot_product(b, q_par)))
        end do
        worst_avg = max(worst_avg, abs(sum_u/sum_w)/max_u, abs(sum_q/sum_w)/max_q)
    end do
    call check(worst_avg < 1.0e-12_dp, '<B.u> = <B.q_par> = 0', worst_avg)

    ! 4: large aspect ratio against Homma 2016 Eqs. 28, 29 (theta = 0, pi)
    r0 = 1.0e6_dp
    rho = 25.0_dp
    worst_28 = 0.0_dp
    worst_29 = 0.0_dp
    do j = 0, 1
        theta = pi*real(j, dp)
        x = [r0 + rho*cos(theta), rho*sin(theta)]
        call background_at(x, r0, .true., flow, q_par, b)
        ratio = dot_product(flow, b/norm2(b)) &
              /(2.0_dp*q_of(rho)*c_light*dp_dr(rho)*cos(theta)/(density(rho)*e_charge*norm2(b)))
        worst_28 = max(worst_28, abs(ratio - 1.0_dp))
        ratio = dot_product(q_par, b/norm2(b)) &
              /(5.0_dp*density(rho)*temperature(rho)*q_of(rho)*c_light*dt_dr(rho)*cos(theta)/(e_charge*norm2(b)))
        worst_29 = max(worst_29, abs(ratio - 1.0_dp))
    end do
    call check(worst_28 < 1.0e-3_dp, 'u_par -> Homma 2016 Eq. 28 for R0/a = 2e4', worst_28)
    call check(worst_29 < 1.0e-3_dp, 'q_par -> Homma 2016 Eq. 29 for R0/a = 2e4', worst_29)

    if (.not. all_passed) error stop 'test_homma_ps_background failed'
    print '(a)', 'PASS: homma_ps_background'

contains

    pure function q_of(r) result(q)
        real(dp), intent(in) :: r
        real(dp) :: q
        q = q0 + q1*(r/a)**2
    end function q_of

    pure function density(r) result(n)
        real(dp), intent(in) :: r
        real(dp) :: n
        n = n0*(1.0_dp - 0.6_dp*(r/a)**2)
    end function density

    pure function temperature(r) result(t)
        real(dp), intent(in) :: r
        real(dp) :: t
        t = t0*(1.0_dp - 0.5_dp*r/a)
    end function temperature

    pure function dn_dr(r) result(d)
        real(dp), intent(in) :: r
        real(dp) :: d
        d = -1.2_dp*n0*r/a**2
    end function dn_dr

    pure function dt_dr(r) result(d)
        real(dp), intent(in) :: r
        real(dp) :: d
        d = -0.5_dp*t0/a
    end function dt_dr

    pure function dp_dr(r) result(d)
        real(dp), intent(in) :: r
        real(dp) :: d
        d = dn_dr(r)*temperature(r) + density(r)*dt_dr(r)
    end function dp_dr

    subroutine background_at(x, r0_in, ps, flow, q_par, b)

        ! flow and q_par at (R, Z) = x; ps = .false.: diamagnetic flow only
        ! (Pfirsch-Schlueter factor switched off by <B^2> = B^2)

        real(dp), intent(in) :: x(2), r0_in
        logical, intent(in) :: ps
        real(dp), intent(out) :: flow(3), q_par(3), b(3)
        type(homma_background_t) :: bg
        real(dp) :: r, e_r(3), b2_avg

        r = hypot(x(1) - r0_in, x(2))
        e_r = [(x(1) - r0_in)/r, 0.0_dp, x(2)/r]
        b = b0/(x(1)*q_of(r))*[-x(2), 0.0_dp, x(1) - r0_in] + [0.0_dp, b0*r0_in/x(1), 0.0_dp]
        bg%mass = 1.6726e-24_dp
        bg%charge = e_charge
        bg%density = density(r)
        bg%temperature = temperature(r)
        bg%coulomb_log = 15.0_dp
        b2_avg = b0**2*(r0_in**2 + r**2/q_of(r)**2)/(r0_in*sqrt(r0_in**2 - r**2))
        if (.not. ps) b2_avg = dot_product(b, b)
        call homma_ps_background(units, bg, dn_dr(r)*e_r, dt_dr(r)*e_r, b, [0.0_dp, 1.0_dp, 0.0_dp], &
                                 b2_avg, flow, q_par)

    end subroutine background_at

    subroutine divergences(x, ps, err, scale)

        ! |div(n u)| by central differences, and the scale |n u|/r

        real(dp), intent(in) :: x(2)
        logical, intent(in) :: ps
        real(dp), intent(out) :: err, scale
        real(dp) :: h, f_rp(3), f_rm(3), f_zp(3), f_zm(3), f(3), qd(3), b(3), r

        r = hypot(x(1) - r0, x(2))
        h = 1.0e-4_dp*r
        call background_at(x + [h, 0.0_dp], r0, ps, f_rp, qd, b)
        f_rp = f_rp*density(hypot(x(1) + h - r0, x(2)))
        call background_at(x - [h, 0.0_dp], r0, ps, f_rm, qd, b)
        f_rm = f_rm*density(hypot(x(1) - h - r0, x(2)))
        call background_at(x + [0.0_dp, h], r0, ps, f_zp, qd, b)
        f_zp = f_zp*density(hypot(x(1) - r0, x(2) + h))
        call background_at(x - [0.0_dp, h], r0, ps, f_zm, qd, b)
        f_zm = f_zm*density(hypot(x(1) - r0, x(2) - h))
        call background_at(x, r0, ps, f, qd, b)
        err = abs(((x(1) + h)*f_rp(1) - (x(1) - h)*f_rm(1))/(2.0_dp*h*x(1)) + (f_zp(3) - f_zm(3))/(2.0_dp*h))
        scale = norm2(f)*density(r)/r

    end subroutine divergences

    subroutine divergences_heat(x, err, scale)

        ! |div(q_wedge + q_par)| by central differences, and the scale |q_wedge|/r

        real(dp), intent(in) :: x(2)
        real(dp), intent(out) :: err, scale
        real(dp) :: h, f_rp(3), f_rm(3), f_zp(3), f_zm(3), f(3), r

        r = hypot(x(1) - r0, x(2))
        h = 1.0e-4_dp*r
        f_rp = heat_flux(x + [h, 0.0_dp])
        f_rm = heat_flux(x - [h, 0.0_dp])
        f_zp = heat_flux(x + [0.0_dp, h])
        f_zm = heat_flux(x - [0.0_dp, h])
        f = heat_flux(x)
        err = abs(((x(1) + h)*f_rp(1) - (x(1) - h)*f_rm(1))/(2.0_dp*h*x(1)) + (f_zp(3) - f_zm(3))/(2.0_dp*h))
        scale = norm2(f)/r

    end subroutine divergences_heat

    function heat_flux(x) result(q)

        real(dp), intent(in) :: x(2)
        real(dp) :: q(3), flow(3), q_par(3), b(3), r, e_r(3)

        call background_at(x, r0, .true., flow, q_par, b)
        r = hypot(x(1) - r0, x(2))
        e_r = [(x(1) - r0)/r, 0.0_dp, x(2)/r]
        q = 2.5_dp*density(r)*temperature(r)*c_light/(e_charge*dot_product(b, b))*cross(b, dt_dr(r)*e_r) + q_par

    end function heat_flux

    pure function cross(u, v) result(w)
        real(dp), intent(in) :: u(3), v(3)
        real(dp) :: w(3)
        w = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
    end function cross

    subroutine check(ok, name, value)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: value
        if (ok) then
            print '(a,a,a,es10.3)', 'ok   ', name, ': ', value
        else
            print '(a,a,a,es10.3)', 'FAIL ', name, ': ', value
            all_passed = .false.
        end if
    end subroutine check

end program test_homma_ps_background
