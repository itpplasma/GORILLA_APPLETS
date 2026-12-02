module anomalous_transport_displacement_mod
!
! Module for anomalous transport displacement calculations.
!
! Contains routines for:
!   - Straight-line radial displacement for anomalous diffusion
!   - Diffusion tensor Cholesky decomposition
!   - Correction velocity computation
!   - Tetrahedron face intersection finding
!

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

contains

subroutine anomalous_transport_displacement(x, ind_tetr, iface, dt, vpar, vperp, &
                                           d_local, rho_bounds, recover_lost, reflected, random_vector, noise_in, &
                                           time_sign)
!
! Computes the displacement vector for anomalous transport and applies it.
!
! This subroutine calculates the perpendicular diffusion tensor and then
! calls displace_by_straight_line to perform the actual displacement
! through the tetrahedral mesh.
!
! The displacement follows:
!   Delta x^i = sqrt(2 * dt) * alpha^{ij} * xi_j + V_c^i * dt
!
! where x^1 = R, x^2 = phi, x^3 = Z (cylindrical coordinates),
! alpha is the Cholesky decomposition of D_perp, xi_j are random numbers
! with zero mean and unit variance, and V_c is the correction velocity.
!
! Input/Output:
!   x(3)      - Particle position in (R, phi, Z) coordinates
!   ind_tetr  - Current tetrahedron index (updated after displacement)
!   iface     - Current face index (updated after displacement)
!   dt        - Time step
!   vpar      - Parallel velocity (for edge disambiguation after displacement)
!   vperp     - Perpendicular velocity (for edge disambiguation after displacement)
! Optional Input:
!   d_local   - Local D_a [cm^2/s] override (thread-private for OMP safety).
!               When present and > 0, supersedes in%anomalous_diffusion_coefficient.
!               Use this when D_a is radially varying (profile mode).
!   rho_bounds(2) - grid_kind = 5 only: minor-radius window [rho_lo, rho_hi];
!               an end point outside is reflected back into it (zero-flux
!               boundary), so the marker does not leave the annular mesh.
!   recover_lost - default true retains legacy axis-directed recovery. False
!               returns any mesh loss to the caller without a second displacement.
!   reflected - reports an endpoint reflection (optional diagnostic).
!   random_vector - returns the existing three unit-variance draws for a paired
!               analytical control variate; does not change their distribution.
!   time_sign - optional sign of the Hamiltonian time steps that follow the kick
!               (default +1). Face disambiguation must use the velocity direction
!               of that subsequent motion: backward characteristics (-1) leave a
!               face the forward velocity enters. Does not change the kick itself.
!   noise_in  - optional three unit-variance draws supplied by the caller (e.g. a
!               separate stream for paired-with/without-diffusion estimators);
!               when absent, the legacy getran draws are used.
!
    use tetra_physics_mod, only: tetra_physics,isinside, pind, tetra_x1
    use collis_ions, only: getran
    use gorilla_applets_types_mod, only: g, counter_t, in
    use tetra_grid_settings_mod, only: grid_kind
    use utils_orbit_timestep_mod, only: identify_particles_entering_annulus
    use find_tetra_mod, only: find_tetra

    real(dp), dimension(3), intent(inout) :: x
    integer, intent(inout)                :: ind_tetr, iface
    real(dp), intent(in)                  :: dt, vpar, vperp
    real(dp), intent(in), optional        :: d_local
    real(dp), intent(in), optional        :: rho_bounds(2)
    logical, intent(in), optional         :: recover_lost
    logical, intent(out), optional        :: reflected
    real(dp), intent(out), optional       :: random_vector(3)
    real(dp), intent(in), optional        :: noise_in(3)
    real(dp), intent(in), optional        :: time_sign

    real(dp), dimension(3) :: displacement, xi, V_c, x_new, x_save, displacement_towards_axis
    real(dp) :: direction_sign

    ! Cholesky decomposition of the perpendicular diffusion tensor
    real(dp), dimension(3,3) :: alpha_perp_mat
    real(dp), dimension(3) :: h_contra, x_local
    real(dp) :: R_local, sqrt_2dt, dist_to_axis, displacement_magnitude
    real(dp) :: D_eff
    real(dp) :: before_reflection(3)
    logical :: boole_lost_inside
    type(counter_t) :: dummy_counter
    real(dp) :: vpar_dummy, vperp_dummy
    integer :: ind_tetr_save, iface_save

    ! Resolve effective D_a: profile-supplied value takes precedence.
    if (present(d_local) .and. d_local > 0.0_dp) then
        D_eff = d_local
    else
        D_eff = in%anomalous_diffusion_coefficient
    end if

    ! Compute position relative to first vertex
    x_local = x - tetra_x1(:,ind_tetr)

    ! Interpolate R (major radius) at current position
    R_local = tetra_physics(pind(ind_tetr))%R1 + dot_product(tetra_physics(pind(ind_tetr))%gR, x_local)

    ! Interpolate h (unit vector along B) at current position using linear approximation
    ! h_i(x) = h_i_1 + grad(h_i) . (x - x1)
    h_contra(1) =  tetra_physics(pind(ind_tetr))%h1_1 + dot_product(tetra_physics(pind(ind_tetr))%gh1, x_local)
    h_contra(2) = (tetra_physics(pind(ind_tetr))%h2_1 + dot_product(tetra_physics(pind(ind_tetr))%gh2, x_local)) / (R_local**2)
    h_contra(3) =  tetra_physics(pind(ind_tetr))%h3_1 + dot_product(tetra_physics(pind(ind_tetr))%gh3, x_local)

    ! Compute Cholesky decomposition of the diffusion tensor
    call compute_diffusion_cholesky(h_contra, R_local, D_eff, alpha_perp_mat)

    ! Compute correction velocity
    call compute_correction_velocity(ind_tetr, h_contra, R_local, D_eff, V_c)

    ! Generate random numbers with zero mean and unit variance
    if (present(noise_in)) then
        xi = noise_in
    else
        call getran(0, xi(1))
        call getran(0, xi(2))
        call getran(0, xi(3))
    end if
    if (present(random_vector)) random_vector = xi

    ! Compute displacement: Delta x^i = sqrt(2 * dt) * alpha^{ij} * xi_j + V_c^i * dt
    ! Note: alpha_perp_mat is lower triangular, so alpha^{ij} * xi_j expands as:
    ! displacement(1) = alpha(1,1)*xi(1)
    ! displacement(2) = alpha(2,1)*xi(1) + alpha(2,2)*xi(2)
    ! displacement(3) = alpha(3,1)*xi(1) + alpha(3,2)*xi(2) + alpha(3,3)*xi(3)
    sqrt_2dt = sqrt(2.0_dp * dt)
    displacement(1) = sqrt_2dt * alpha_perp_mat(1,1) * xi(1) + V_c(1) * dt
    displacement(2) = sqrt_2dt * (alpha_perp_mat(2,1) * xi(1) + alpha_perp_mat(2,2) * xi(2)) + V_c(2) * dt
    displacement(3) = sqrt_2dt * (alpha_perp_mat(3,1) * xi(1) + alpha_perp_mat(3,2) * xi(2) &
                                + alpha_perp_mat(3,3) * xi(3)) + V_c(3) * dt

    if (present(reflected)) reflected = .false.
    if (present(rho_bounds) .and. grid_kind.eq.5) then
        before_reflection = displacement
        call reflect_displacement_rho(x, displacement, rho_bounds)
        if (present(reflected)) reflected = any(displacement /= before_reflection)
    end if

    ! Save original state before displacement
    x_save = x
    ind_tetr_save = ind_tetr
    iface_save = iface

    direction_sign = 1.0_dp
    if (present(time_sign)) direction_sign = sign(1.0_dp, time_sign)
    call displace_by_straight_line(x, ind_tetr, iface, displacement, vpar, vperp, direction_sign, &
                                   present(time_sign))

    if (ind_tetr.eq.-1 .and. present(recover_lost)) then
        if (.not.recover_lost) return
    end if

    ! Check if particle was lost and attempt recovery
    if (ind_tetr.eq.-1) then
        ! Push across the annulus if applicable
        if ((grid_kind.eq.2).or.(grid_kind.eq.3)) then
            dummy_counter%lost_inside = 0
            call identify_particles_entering_annulus(x, dummy_counter, boole_lost_inside)
            if (boole_lost_inside) then
                ! Reflect particle across the magnetic axis
                x_new = 3*(/g%raxis, x(2), g%zaxis/) - 2*x
                vpar_dummy = 0.0_dp
                vperp_dummy = 0.0_dp
                call find_tetra(x_new, vpar_dummy, vperp_dummy, ind_tetr, iface)
                if (ind_tetr.ne.-1) then
                    x = x_new
                endif
            endif
        endif

        ! If lost at outer boundary,
        ! displace toward the magnetic axis with the same distance magnitude
        if (ind_tetr.eq.-1) then
            x = x_save
            ind_tetr = ind_tetr_save
            iface = iface_save
            ! Keep phi unchanged, displace R and Z toward axis by the displacement magnitude
            displacement_towards_axis(1) = g%raxis - x(1)
            displacement_towards_axis(2) = 0.0_dp
            displacement_towards_axis(3) = g%zaxis - x(3)
            dist_to_axis = sqrt(displacement_towards_axis(1)**2 + displacement_towards_axis(3)**2)
            displacement_magnitude = sqrt(displacement(1)**2 + displacement(2)**2 + displacement(3)**2)
            if (dist_to_axis > 0.0_dp) then
                displacement_towards_axis(1) = displacement_towards_axis(1) * displacement_magnitude / dist_to_axis
                displacement_towards_axis(3) = displacement_towards_axis(3) * displacement_magnitude / dist_to_axis
            endif
            call displace_by_straight_line(x, ind_tetr, iface, displacement_towards_axis, vpar, vperp, &
                                           direction_sign, present(time_sign))
        endif
    endif

end subroutine anomalous_transport_displacement

subroutine reflect_displacement_rho(x, displacement, rho_bounds)
!
! grid_kind = 5 (concentric circles about R0): reflect the end point of the
! displacement at rho_bounds(1) and rho_bounds(2) in minor radius, keeping its
! poloidal and toroidal angles, and clamp it into the window.
!
    use tetra_grid_settings_mod, only: R0_analytic_circ

    real(dp), intent(in)    :: x(3), rho_bounds(2)
    real(dp), intent(inout) :: displacement(3)

    real(dp) :: dR, dZ, rho_e, rho_n

    dR = x(1) + displacement(1) - R0_analytic_circ
    dZ = x(3) + displacement(3)
    rho_e = sqrt(dR**2 + dZ**2)
    if (rho_e <= 0.0_dp) return
    rho_n = rho_e
    if (rho_n > rho_bounds(2)) rho_n = 2.0_dp * rho_bounds(2) - rho_n
    if (rho_n < rho_bounds(1)) rho_n = 2.0_dp * rho_bounds(1) - rho_n
    rho_n = min(max(rho_n, rho_bounds(1)), rho_bounds(2))
    if (rho_n /= rho_e) then
        displacement(1) = R0_analytic_circ + dR * rho_n / rho_e - x(1)
        displacement(3) = dZ * rho_n / rho_e - x(3)
    end if

end subroutine reflect_displacement_rho

! ====================================================================
subroutine compute_diffusion_cholesky(h_contra, R_local, D_perp, alpha_perp_mat)
!
! Computes the Cholesky decomposition of the perpendicular diffusion tensor.
!
! The perpendicular diffusion tensor is:
!   D_perp^{ij} = D_perp * (g^{ij} - h^i * h^j)
!
! where g^{ij} is the contravariant metric tensor (cylindrical coordinates:
! g^{11} = g^{33} = 1, g^{22} = 1/R^2, off-diagonal = 0) and h^i are the
! contravariant components of the unit vector in the magnetic field direction.
!
! The Cholesky decomposition produces a lower triangular matrix alpha such that
! D_perp = alpha * alpha^T.
!
! Input:
!   h_contra(3) - Contravariant components of the magnetic field unit vector
!   R_local     - Local major radius
!   D_perp      - Perpendicular diffusion coefficient (scalar)
!
! Output:
!   alpha_perp_mat(3,3) - Lower triangular Cholesky factor
!
    real(dp), dimension(3), intent(in)    :: h_contra
    real(dp), intent(in)                  :: R_local, D_perp
    real(dp), dimension(3,3), intent(out) :: alpha_perp_mat

    real(dp), dimension(3,3) :: D_perp_mat, g_mat
    real(dp) :: arg_sqrt, eps_cholesky

    ! Small regularization parameter for Cholesky decomposition
    eps_cholesky = 1.0d-20

    ! Contravariant metric tensor for cylindrical coordinates (R, phi, Z)
    ! g^{11} = 1, g^{22} = 1/R^2, g^{33} = 1, off-diagonal = 0
    g_mat = 0.0_dp
    g_mat(1,1) = 1.0_dp
    g_mat(2,2) = 1.0_dp / (R_local**2)
    g_mat(3,3) = 1.0_dp

    ! Perpendicular diffusion tensor: D_perp^{ij} = D_perp * (g^{ij} - h^i * h^j)
    D_perp_mat(1,1) = D_perp * (g_mat(1,1) - h_contra(1) * h_contra(1))
    D_perp_mat(1,2) = D_perp * (g_mat(1,2) - h_contra(1) * h_contra(2))
    D_perp_mat(1,3) = D_perp * (g_mat(1,3) - h_contra(1) * h_contra(3))
    D_perp_mat(2,1) = D_perp * (g_mat(2,1) - h_contra(2) * h_contra(1))
    D_perp_mat(2,2) = D_perp * (g_mat(2,2) - h_contra(2) * h_contra(2))
    D_perp_mat(2,3) = D_perp * (g_mat(2,3) - h_contra(2) * h_contra(3))
    D_perp_mat(3,1) = D_perp * (g_mat(3,1) - h_contra(3) * h_contra(1))
    D_perp_mat(3,2) = D_perp * (g_mat(3,2) - h_contra(3) * h_contra(2))
    D_perp_mat(3,3) = D_perp * (g_mat(3,3) - h_contra(3) * h_contra(3))

    ! Cholesky decomposition: alpha_perp such that D_perp = alpha_perp * alpha_perp^T
    ! Row 1
    arg_sqrt = max(D_perp_mat(1,1), eps_cholesky)
    alpha_perp_mat(1,1) = sqrt(arg_sqrt)
    alpha_perp_mat(1,2) = 0.0_dp
    alpha_perp_mat(1,3) = 0.0_dp
    ! Row 2
    alpha_perp_mat(2,1) = D_perp_mat(1,2) / alpha_perp_mat(1,1)
    arg_sqrt = max(D_perp_mat(2,2) - alpha_perp_mat(2,1)**2, eps_cholesky)
    alpha_perp_mat(2,2) = sqrt(arg_sqrt)
    alpha_perp_mat(2,3) = 0.0_dp
    ! Row 3
    alpha_perp_mat(3,1) = D_perp_mat(1,3) / alpha_perp_mat(1,1)
    alpha_perp_mat(3,2) = (D_perp_mat(2,3) - alpha_perp_mat(2,1) * alpha_perp_mat(3,1)) / alpha_perp_mat(2,2)
    arg_sqrt = max(D_perp_mat(3,3) - alpha_perp_mat(3,1)**2 - alpha_perp_mat(3,2)**2, eps_cholesky)
    alpha_perp_mat(3,3) = sqrt(arg_sqrt)

end subroutine compute_diffusion_cholesky

! ====================================================================
subroutine compute_correction_velocity(ind_tetr, h_contra, R_local, D_perp, V_c)
!
! Computes the correction velocity for the stochastic differential equation.
!
! The correction velocity is:
!   V_c^i = V^i + (1/sqrt(g)) * d/dx^j (sqrt(g) * D_perp^{ij})
!         = V^i + dD_perp^{ij}/dx^j + D_perp^{i1}/R
!
! where V^i is the drift velocity (set to zero for now), and the second term
! comes from the coordinate system (cylindrical: sqrt(g) = R).
!
! The derivative of the diffusion tensor is:
!   dD_perp^{ij}/dx^j = -D_perp * (h^i * dh^j/dx^j + h^j * dh^i/dx^j)
!
! Input:
!   ind_tetr    - Current tetrahedron index
!   h_contra(3) - Contravariant components of the magnetic field unit vector
!   R_local     - Local major radius
!   D_perp      - Perpendicular diffusion coefficient (scalar)
!
! Output:
!   V_c(3)      - Correction velocity
!
    use tetra_physics_mod, only: tetra_physics, pind, tetra_x1

    integer, intent(in)                   :: ind_tetr
    real(dp), dimension(3), intent(in)    :: h_contra
    real(dp), intent(in)                  :: R_local, D_perp
    real(dp), dimension(3), intent(out)   :: V_c

    real(dp), dimension(3) :: V, partial_D_perp_ij_partial_xj, D_perp_i1
    real(dp), dimension(3,3) :: grad_h_contra  ! grad_h_contra(i,j) = dh^i/dx^j
    real(dp) :: div_h_contra

    ! Drift velocity (set to zero for now)
    V = 0.0_dp

    ! Gradient of contravariant h components: grad_h_contra(i,j) = dh^i/dx^j
    ! For cylindrical coordinates, h^i = g^{ij} h_j, so:
    ! h^1 = h_1, h^2 = h_2/R^2, h^3 = h_3
    ! dh^1/dx^j = dh_1/dx^j = gh1(j)
    ! dh^2/dx^j = d(h_2/R^2)/dx^j = gh2(j)/R^2 - 2*h^2/R * dR/dx^j
    ! dh^3/dx^j = dh_3/dx^j = gh3(j)
    grad_h_contra(1,:) = tetra_physics(pind(ind_tetr))%gh1
    grad_h_contra(2,:) = tetra_physics(pind(ind_tetr))%gh2 / (R_local**2) &
                       - 2.0_dp * h_contra(2) / R_local * tetra_physics(pind(ind_tetr))%gR
    grad_h_contra(3,:) = tetra_physics(pind(ind_tetr))%gh3

    ! Divergence of h^j: div_h_contra = dh^j/dx^j (sum over j)
    div_h_contra = grad_h_contra(1,1) + grad_h_contra(2,2) + grad_h_contra(3,3)

    ! Derivative of perpendicular diffusion tensor: dD_perp^{ij}/dx^j = -D_perp * (h^i * dh^j/dx^j + h^j * dh^i/dx^j)
    ! Summed over j, this gives a vector (one component for each i)
    partial_D_perp_ij_partial_xj(1) = -D_perp * ( &
        h_contra(1) * div_h_contra + &
        h_contra(1) * grad_h_contra(1,1) + h_contra(2) * grad_h_contra(1,2) + h_contra(3) * grad_h_contra(1,3))
    partial_D_perp_ij_partial_xj(2) = -D_perp * ( &
        h_contra(2) * div_h_contra + &
        h_contra(1) * grad_h_contra(2,1) + h_contra(2) * grad_h_contra(2,2) + h_contra(3) * grad_h_contra(2,3))
    partial_D_perp_ij_partial_xj(3) = -D_perp * ( &
        h_contra(3) * div_h_contra + &
        h_contra(1) * grad_h_contra(3,1) + h_contra(2) * grad_h_contra(3,2) + h_contra(3) * grad_h_contra(3,3))

    ! Compute D_perp^{i1} = D_perp * (g^{i1} - h^i * h^1)
    ! For cylindrical coordinates: g^{11} = 1, g^{21} = g^{31} = 0
    ! So: D_perp^{11} = D_perp * (1 - h^1 * h^1)
    !     D_perp^{21} = D_perp * (0 - h^2 * h^1) = -D_perp * h^2 * h^1
    !     D_perp^{31} = D_perp * (0 - h^3 * h^1) = -D_perp * h^3 * h^1
    D_perp_i1(1) = D_perp * (1.0_dp - h_contra(1) * h_contra(1))
    D_perp_i1(2) = -D_perp * h_contra(2) * h_contra(1)
    D_perp_i1(3) = -D_perp * h_contra(3) * h_contra(1)

    ! Correction velocity: V_c^i = V^i + dD_perp^{ij}/dx^j + D_perp^{i1}/R
    V_c(1) = V(1) + partial_D_perp_ij_partial_xj(1) + D_perp_i1(1) / R_local
    V_c(2) = V(2) + partial_D_perp_ij_partial_xj(2) + D_perp_i1(2) / R_local
    V_c(3) = V(3) + partial_D_perp_ij_partial_xj(3) + D_perp_i1(3) / R_local

end subroutine compute_correction_velocity

! ====================================================================
subroutine displace_by_straight_line(x, ind_tetr, iface, displacement, vpar, vperp, time_sign, &
                                     crossed_faces_exit)
!
! Displaces a particle along a straight line through the tetrahedral mesh.
!
! This version traverses tetrahedra along the displacement path instead of
! using find_tetra after each displacement. This is much more efficient as
! it only needs to check faces of the current tetrahedron rather than
! searching through all tetrahedra.
!
! After displacement, if the particle is close to a tetrahedron face,
! uses velocity-based disambiguation (like find_tetra) to determine
! the correct tetrahedron assignment.
!
! Input/Output:
!   x(3)        - Particle position in cylindrical (R, phi, Z) coordinates
!   ind_tetr    - Current tetrahedron index (updated after displacement)
!   iface       - Current face index (updated after displacement)
!   displacement(3) - Displacement vector in cylindrical (R, phi, Z) coordinates
!   vpar        - Parallel velocity (for edge disambiguation)
!   vperp       - Perpendicular velocity (for edge disambiguation)
!   time_sign   - Sign of the subsequent Hamiltonian time steps (+1 forward)
!   crossed_faces_exit - Response-provider traversal: a face the ray moves out
!                 through while the point already lies on or outside it is
!                 crossed at zero length (its intersection parameter -d/(n.dir)
!                 is a path length, so a roundoff distance on a shallow face
!                 maps to a large negative t that the legacy test rejects).
!                 No intersection then means a lost marker, never a full move
!                 inside the old cell. Legacy callers keep the old behaviour.
!
    use tetra_physics_mod, only: tetra_physics, pind, tetra_x1
    use tetra_grid_mod, only: tetra_grid
    use pusher_tetra_func_mod, only: pusher_handover2neighbour
    use constants, only: eps
    use supporting_functions_mod, only: logical2integer
    use pusher_tetra_rk_mod, only: normal_velocity_func, normal_distances_func, &
                                   initialize_pusher_tetra_rk_mod, rk4_step, initialize_const_motion_rk
    use supporting_functions_mod, only: logical2integer, bmod_func

    real(dp), dimension(3), intent(inout) :: x
    integer, intent(inout)                :: ind_tetr, iface
    real(dp), dimension(3), intent(in)    :: displacement
    real(dp), intent(in)                  :: vpar, vperp, time_sign
    logical, intent(in)                   :: crossed_faces_exit

    real(dp) :: remaining_distance, distance_to_face, dist_min, total_distance
    real(dp), dimension(3) :: direction, z_rel
    integer :: hit_face, iper_phi, ind_tetr_old
    integer :: max_crossings, crossing_count
    ! Variables for edge/face disambiguation (like in find_tetra)
    real(dp), dimension(4) :: cur_dist_value, z, dzdtau
    logical, dimension(4) :: boole_plane_conv, boole_plane_conv_temp
    integer :: n_plane_conv, ind_normdist, l, ind_tetr_save, iface_handover, iface_new, iface_new_save
    integer :: counter_vnorm_pos, i_tetra_try
    integer, dimension(:), allocatable :: ind_tetr_tried
    real(dp) :: vnorm, vperp2, perpinv, bmod
    real(dp), dimension(3) :: x_save

    ! Compute total displacement distance and direction
    total_distance = sqrt(displacement(1)**2 + displacement(2)**2 + displacement(3)**2)
    if (total_distance < 1.0d-15) return  ! No displacement

    direction = displacement / total_distance
    remaining_distance = total_distance

    ! Maximum number of tetrahedron crossings to prevent infinite loops
    max_crossings = 10000
    crossing_count = 0

    ! Use relative tolerance based on tetrahedron size, consistent with find_tetra_face_intersection
    dist_min = eps * abs(tetra_physics(pind(ind_tetr))%dist_ref)

    ! Traverse tetrahedra until displacement is complete
    do while (remaining_distance > dist_min .and. crossing_count < max_crossings)
        crossing_count = crossing_count + 1

        ! Compute position relative to first vertex of current tetrahedron
        z_rel = x - tetra_x1(:,ind_tetr)

        ! Find intersection with tetrahedron faces
        call find_tetra_face_intersection(z_rel, direction, ind_tetr, distance_to_face, hit_face, &
                                          crossed_faces_exit)

        if (hit_face == 0 .and. crossed_faces_exit) then
            ! A closed cell always has an exit along any direction.
            ind_tetr = -1
            iface = -1
            return
        endif

        if (hit_face == 0) then
            ! No valid intersection found - this shouldn't happen if particle is inside
            ! Move the full remaining distance and exit
            x = x + remaining_distance * direction
            exit
        endif

        if (distance_to_face >= remaining_distance) then
            ! Displacement ends within this tetrahedron
            x = x + remaining_distance * direction
            remaining_distance = 0.0_dp
            ! Set iface = 0 since particle is in the interior, not on a face
            ! This is consistent with find_tetra behavior
            iface = 0
        else
            ! Move to the face and continue to next tetrahedron
            x = x + distance_to_face * direction

            ! Get the neighboring tetrahedron
            ind_tetr_old = ind_tetr
            call pusher_handover2neighbour(ind_tetr_old, ind_tetr, hit_face, x, iper_phi)

            ! Update iface to the entry face of the new tetrahedron
            iface = hit_face

            ! Check if we've left the domain
            if (ind_tetr == -1) then
                ! Particle has left the tetrahedral mesh
                exit
            endif

            remaining_distance = remaining_distance - distance_to_face
        endif
    enddo

    ! Edge/face disambiguation: check if particle is close to any tetrahedron face
    ! and use velocity-based disambiguation (like find_tetra) to determine
    ! the correct tetrahedron assignment
    if (ind_tetr /= -1) then
        z_rel = x - tetra_x1(:,ind_tetr)

        ! Calculate distances to all 4 faces
        do ind_normdist = 1, 4
            if (ind_normdist /= 1) then
                cur_dist_value(ind_normdist) = &
                    sum(tetra_physics(pind(ind_tetr))%anorm(:,ind_normdist) * z_rel)
            else
                cur_dist_value(ind_normdist) = &
                    sum(tetra_physics(pind(ind_tetr))%anorm(:,ind_normdist) * z_rel) + &
                    tetra_physics(pind(ind_tetr))%dist_ref
            endif
        enddo

        ! Check if particle is close to any face (converged on plane)
        boole_plane_conv = abs(cur_dist_value) <= (eps * abs(tetra_physics(pind(ind_tetr))%dist_ref))
        n_plane_conv = sum(logical2integer(boole_plane_conv), 1)

        ! If close to one or more faces, use velocity to disambiguate (like find_tetra)
        if (n_plane_conv > 0) then
            ! Set up z vector: position relative to x1 and parallel velocity
            z(1:3) = x - tetra_x1(:,ind_tetr)
            z(4) = vpar

            ! Temporary iface
            iface_new = minloc(abs(cur_dist_value), 1)

            ! Allocate and initialize vector with tried indices
            allocate(ind_tetr_tried(2*n_plane_conv))
            ind_tetr_tried = 0

            ! Compute perpendicular invariant at the new position (needed by initialize_pusher_tetra_rk_mod)
            vperp2 = vperp**2
            bmod = bmod_func(z(1:3), ind_tetr)
            perpinv = -0.5_dp * vperp2 / bmod
            call initialize_const_motion_rk(perpinv, perpinv**2)

            ! Loop over all possible tetrahedra options
            try_loop: do i_tetra_try = 1, (2*n_plane_conv)
                if (ind_tetr == -1) exit

                ! Write 'tried' tetrahedron in 'memory'-vector
                ind_tetr_tried(i_tetra_try) = ind_tetr

                z(1:3) = x - tetra_x1(:,ind_tetr)

                call initialize_pusher_tetra_rk_mod(ind_tetr, x, iface_new, vpar, time_sign)

                cur_dist_value = normal_distances_func(z(1:3))

                boole_plane_conv_temp = abs(cur_dist_value) <= (eps * abs(tetra_physics(pind(ind_tetr))%dist_ref))

                ! Call rk4 at z with dtau = 0 to get the velocity
                call rk4_step(z, 0.0_dp, dzdtau)

                ! Now, ALL normal velocities, where particle is converged on plane, must be positive
                counter_vnorm_pos = 0
                do l = 1, 4
                    if (.not. boole_plane_conv_temp(l)) cycle
                    vnorm = normal_velocity_func(l, dzdtau, z)
                    if (vnorm > 0.0_dp) then
                        counter_vnorm_pos = counter_vnorm_pos + 1
                    endif
                enddo

                if (counter_vnorm_pos == n_plane_conv) then
                    iface = iface_new
                    exit try_loop  ! Tetrahedron was found
                else
                    ind_tetr_save = ind_tetr
                    x_save = x
                    iface_new_save = iface_new

                    do l = 1, 4
                        if (.not. boole_plane_conv_temp(l)) cycle
                        vnorm = normal_velocity_func(l, dzdtau, z)
                        if (vnorm > 0.0_dp) cycle
                        iface_new = l
                        call pusher_handover2neighbour(ind_tetr_save, ind_tetr, iface_new, x, iper_phi)

                        if (any(ind_tetr == ind_tetr_tried) .or. (ind_tetr == -1)) then
                            x = x_save
                            iface_new = iface_new_save
                        else
                            exit  ! New try
                        endif
                    enddo
                endif

            enddo try_loop

            deallocate(ind_tetr_tried)

            if (ind_tetr == -1) then
                iface = -1
            endif
        endif
    endif

end subroutine displace_by_straight_line

! ====================================================================
subroutine find_tetra_face_intersection(start_point, direction, ind_tetr, &
                                        distance_to_face, hit_face, crossed_faces_exit)
!
! Finds the intersection of a ray with a tetrahedron's faces.
!
! Uses the pre-computed face normals from tetra_physics to find which face
! the ray exits through. This is analogous to how the particle pusher works.
!
! The tetrahedron face normals point INWARD. A particle inside the tetrahedron
! will cross face i when the normal distance to face i becomes negative.
! For a ray from start_point in direction 'direction', we find when:
!   normal_distance(t) = normal_distance_0 + t * (anorm . direction) = 0
!
! Special handling for particles on a face:
!   When a particle is exactly on a face (normal_dist_0 ≈ 0), we need to
!   determine if it should exit through that face. We accept t_intersect >= 0
!   but when multiple faces have t ≈ 0, we pick the one we're moving towards
!   most strongly (largest negative normal_dot_dir).
!
! Face indexing in GORILLA:
!   Face 1: opposite to vertex 1 (contains vertices 2,3,4)
!   Face 2: opposite to vertex 2 (contains vertices 1,3,4)
!   Face 3: opposite to vertex 3 (contains vertices 1,2,4)
!   Face 4: opposite to vertex 4 (contains vertices 1,2,3)
!
! Input:
!   start_point(3)    - Starting position inside the tetrahedron (relative to x1)
!   direction(3)      - Direction vector of the ray (NOT necessarily unit)
!   ind_tetr          - Index of the current tetrahedron
!
! Output:
!   distance_to_face  - Distance along direction to the exit face
!                       (in units of |direction|, so actual distance = distance_to_face * |direction|)
!   hit_face          - Index of the exit face (1-4), or 0 if no valid intersection
!
    use tetra_physics_mod, only: tetra_physics, pind, tetra_x1
    use constants, only: eps

    real(dp), intent(in)  :: start_point(3)
    real(dp), intent(in)  :: direction(3)
    integer,  intent(in)  :: ind_tetr
    real(dp), intent(out) :: distance_to_face
    integer,  intent(out) :: hit_face
    logical,  intent(in), optional :: crossed_faces_exit

    real(dp) :: normal_dot_dir, normal_dist_0, t_intersect, dist_min
    real(dp) :: best_normal_dot_dir
    integer  :: iface

    hit_face = 0
    distance_to_face = huge(distance_to_face)
    best_normal_dot_dir = 0.0_dp

    ! Use relative tolerance based on tetrahedron size, consistent with isinside()
    dist_min = eps * abs(tetra_physics(pind(ind_tetr))%dist_ref)

    ! Loop over all 4 faces
    do iface = 1, 4
        ! Compute: anorm . direction
        ! If negative, the ray is moving towards this face (since normals point inward)
        normal_dot_dir = dot_product(tetra_physics(pind(ind_tetr))%anorm(:,iface), direction)

        ! Only consider faces we're moving towards (normal_dot_dir < 0 means moving towards the face)
        if (normal_dot_dir >= -dist_min) cycle

        ! Compute current normal distance to this face
        ! For face 1: includes dist_ref offset
        ! For faces 2-4: just anorm . x_local where x_local = position relative to x1
        if (iface == 1) then
            normal_dist_0 = dot_product(tetra_physics(pind(ind_tetr))%anorm(:,1), start_point) &
                          + tetra_physics(pind(ind_tetr))%dist_ref
        else
            normal_dist_0 = dot_product(tetra_physics(pind(ind_tetr))%anorm(:,iface), start_point)
        endif

        ! Solve for t: normal_dist_0 + t * normal_dot_dir = 0
        ! => t = -normal_dist_0 / normal_dot_dir
        t_intersect = -normal_dist_0 / normal_dot_dir

        if (present(crossed_faces_exit)) then
            ! On or outside a face while moving out through it: cross now.
            if (crossed_faces_exit .and. normal_dist_0 <= 0.0_dp) t_intersect = 0.0_dp
        endif

        ! Accept intersections in forward direction (t >= -dist_min to handle numerical noise)
        if (t_intersect < -dist_min) cycle

        ! Determine if this is the best candidate
        if (t_intersect < distance_to_face - dist_min) then
            ! Clearly closer than current best
            distance_to_face = t_intersect
            hit_face = iface
            best_normal_dot_dir = normal_dot_dir
        else if (abs(t_intersect - distance_to_face) <= dist_min) then
            ! Similar distance (particle near an edge/corner) - pick face we're moving towards most strongly
            if (normal_dot_dir < best_normal_dot_dir) then
                distance_to_face = t_intersect
                hit_face = iface
                best_normal_dot_dir = normal_dot_dir
            endif
        endif
    enddo

end subroutine find_tetra_face_intersection

end module anomalous_transport_displacement_mod
