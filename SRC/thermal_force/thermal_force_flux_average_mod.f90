module thermal_force_flux_average_mod

! Flux-surface average <B^2>(s) of an axisymmetric GORILLA field, tabulated
! once at start-up for the Pfirsch-Schlueter background (homma_ps_background).
!
! From start points on the outboard midplane a field line is followed for one
! poloidal turn with GORILLA in field-line mode (bmod_multiplier, as for the
! fluxtube volume of fluxtv_mod), and
!   <B^2> = sum B^2 dV / sum dV,   dV = dl/B,
! with dV the fluxtube volume of each tetrahedron pass
! (pusher_tetr_flux_tube_volume) and |B| at the midpoint of the pass. In an
! axisymmetric field one poloidal turn covers the flux surface. s follows from
! psi_pol = A_phi of the mesh (eval_s_from_psi_pol), which bmod_multiplier
! leaves unchanged; |B| is divided by bmod_multiplier.

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use constants, only: pi

    implicit none

    private

    real(dp), allocatable :: s_table(:), r_table(:), b2_table(:)

    public :: tabulate_b2_flux_average, b2_flux_average, write_b2_flux_average

contains

subroutine tabulate_b2_flux_average(n_surfaces, bmod_multiplier)

    ! GORILLA in field-line mode with bmod_multiplier, flux profiles loaded.
    ! Start points R = R_axis + rho_max k/(n_surfaces + 1), Z = Z_axis, with
    ! rho_max from the outermost mesh vertex; field lines that leave the mesh
    ! are dropped.

    use tetra_physics_mod, only: mag_axis_R0, mag_axis_Z0
    use tetra_grid_mod, only: verts_rphiz
    use tetra_grid_settings_mod, only: grid_kind

    integer, intent(in) :: n_surfaces
    real(dp), intent(in) :: bmod_multiplier
    real(dp) :: s_all(n_surfaces), b2_all(n_surfaces), r_all(n_surfaces), rho_max
    logical :: ok(n_surfaces)
    integer :: k

    ! magnetic axis known in cylindrical coordinates (tetra_physics_mod)
    select case (grid_kind)
    case (2, 4, 5)
    case default
        error stop 'thermal force: <B^2> needs the magnetic axis, known for grid_kind = 2, 4, 5 only'
    end select

    rho_max = maxval(verts_rphiz(1,:)) - mag_axis_R0
    do k = 1, n_surfaces
        r_all(k) = mag_axis_R0 + rho_max*real(k, dp)/real(n_surfaces + 1, dp)
        call poloidal_turn([r_all(k), 0.0_dp, mag_axis_Z0], mag_axis_R0, mag_axis_Z0, bmod_multiplier, &
                           s_all(k), b2_all(k), ok(k))
    end do
    if (count(ok) < 2) error stop 'thermal force: <B^2> found on fewer than two flux surfaces'

    s_table = pack(s_all, ok)
    r_table = pack(r_all, ok)
    b2_table = pack(b2_all, ok)
    if (any(s_table(2:) <= s_table(:size(s_table)-1))) &
        error stop 'thermal force: <B^2>: s does not increase along the outboard midplane'
    print '(a,i0,a,f8.5,a,f8.5)', ' thermal force: <B^2> on ', size(s_table), ' flux surfaces, s = ', &
        s_table(1), ' ... ', s_table(size(s_table))

end subroutine tabulate_b2_flux_average

subroutine poloidal_turn(x_start, r_axis, z_axis, bmod_multiplier, s, b2_average, ok)

    ! One poloidal turn of the field line through x_start, see the module header.

    use tetra_physics_mod, only: tetra_physics
    use find_tetra_mod, only: find_tetra
    use pusher_tetra_rk_mod, only: pusher_tetra_rk, initialize_const_motion_rk
    use fluxtv_pusher_mod, only: pusher_tetr_flux_tube_volume, initialize_const_motion_fluxtv
    use profile_data_mod, only: eval_s_from_psi_pol

    real(dp), intent(in) :: x_start(3), r_axis, z_axis, bmod_multiplier
    real(dp), intent(out) :: s, b2_average
    logical, intent(out) :: ok
    integer, parameter :: max_passes = 10000000
    real(dp), parameter :: v_line = 1.0e7_dp, t_pass_max = 1.0_dp     ! cm/s, s
    real(dp) :: x(3), x_in(3), z_final(3), z_mid(3), vpar, vpar_in, t_pass, d_vol, bmod, frac
    real(dp) :: theta_old, theta_new, d_theta, theta_sum, vol_sum, b2_vol_sum
    integer :: ind_tetr, ind_in, iface, iper, n_pass
    logical :: boole_t_finished, boole_failed

    ok = .false.
    s = 0.0_dp
    b2_average = 0.0_dp
    x = x_start
    vpar = v_line
    call find_tetra(x, vpar, 0.0_dp, ind_tetr, iface)
    if (ind_tetr == -1) return
    s = eval_s_from_psi_pol(tetra_physics(ind_tetr)%Aphi1 + sum(tetra_physics(ind_tetr)%gAphi*(x - tetra_physics(ind_tetr)%x1)))

    call initialize_const_motion_rk(0.0_dp, 0.0_dp)
    call initialize_const_motion_fluxtv(0.0_dp, 0.0_dp)
    theta_old = atan2(x(3) - z_axis, x(1) - r_axis)
    theta_sum = 0.0_dp
    vol_sum = 0.0_dp
    b2_vol_sum = 0.0_dp

    do n_pass = 1, max_passes
        x_in = x
        ind_in = ind_tetr
        vpar_in = vpar
        call pusher_tetra_rk(ind_tetr, iface, x, vpar, z_final, t_pass_max, t_pass, boole_t_finished, iper, &
                             boole_failed)
        if (ind_tetr == -1 .or. boole_failed) return
        d_vol = 0.0_dp
        call pusher_tetr_flux_tube_volume(ind_in, x_in, z_final, vpar_in, t_pass, d_vol)
        z_mid = 0.5_dp*(x_in - tetra_physics(ind_in)%x1 + z_final)
        bmod = (tetra_physics(ind_in)%bmod1 + sum(tetra_physics(ind_in)%gb*z_mid))/bmod_multiplier

        theta_new = atan2(x(3) - z_axis, x(1) - r_axis)
        d_theta = modulo(theta_new - theta_old + pi, 2.0_dp*pi) - pi
        frac = 1.0_dp
        if (abs(theta_sum + d_theta) >= 2.0_dp*pi) frac = (2.0_dp*pi - abs(theta_sum))/abs(d_theta)
        vol_sum = vol_sum + frac*d_vol
        b2_vol_sum = b2_vol_sum + frac*bmod**2*d_vol
        if (frac < 1.0_dp) then
            b2_average = b2_vol_sum/vol_sum
            ok = .true.
            return
        end if
        theta_sum = theta_sum + d_theta
        theta_old = theta_new
    end do

end subroutine poloidal_turn

pure function b2_flux_average(s) result(b2)

    ! Linear interpolation in s, constant beyond the table ends.

    real(dp), intent(in) :: s
    real(dp) :: b2
    integer :: i, n
    real(dp) :: w

    n = size(s_table)
    if (s <= s_table(1)) then
        b2 = b2_table(1)
    else if (s >= s_table(n)) then
        b2 = b2_table(n)
    else
        i = 1
        do while (s_table(i + 1) < s)
            i = i + 1
        end do
        w = (s - s_table(i))/(s_table(i + 1) - s_table(i))
        b2 = (1.0_dp - w)*b2_table(i) + w*b2_table(i + 1)
    end if

end function b2_flux_average

subroutine write_b2_flux_average(filename)

    character(len=*), intent(in) :: filename
    integer :: unit, i

    open(newunit=unit, file=filename, status='replace', action='write')
    write(unit, '(a)') '# s, R_start_cm (outboard midplane), <B^2>_G2'
    do i = 1, size(s_table)
        write(unit, '(3es24.16)') s_table(i), r_table(i), b2_table(i)
    end do
    close(unit)

end subroutine write_b2_flux_average

end module thermal_force_flux_average_mod
