module utils_scef_electric_potential_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

contains

subroutine allocate_electric_potential_type

    use gorilla_applets_types_mod, only: ep, in
    use tetra_grid_mod, only: nvert
    use tetra_grid_settings_mod, only: grid_size

    allocate(ep%rho_flux_layer(grid_size(1)))
    allocate(ep%rho_vert(nvert))
    allocate(ep%phi_elec_from_rho(nvert))
    allocate(ep%average_abs_phi_elec_from_rho(max(1,in%n_electric_potential_updates)))
    allocate(ep%total_tracing_time(max(1,in%n_electric_potential_updates)))

end subroutine allocate_electric_potential_type

subroutine initialize_flux_shell_grid

    !One-time per-flux-shell grid setup: flux-topology mapping, s-vertex coordinates,
    !and shell volumes. All three depend only on the tetrahedral grid.

    call associate_flux_labels_with_tetrahedra_and_vertices
    call calc_s_vertices
    call calc_s_shell_volumes

end subroutine initialize_flux_shell_grid

subroutine perform_electric_potential_update(i)

    use gorilla_applets_types_mod, only: c, output, grid_t, in, ep, one_d
    use gorilla_settings_mod, only: boole_time_Hamiltonian, coord_system
    use tetra_grid_mod, only: ntetr, nvert
    use tetra_physics_mod, only: make_tetra_physics, phi_elec
    use field_mod, only: ipert

    integer, intent(in) :: i
    real(dp) :: r=0.0_dp !under-relaxation factor
    logical :: boole_print_1d_data = .false.

    if (boole_time_Hamiltonian.eqv..false.) then
        print*, "Error, variable 'boole_time_Hamiltonian' must be set to '.true.' for electric potential update to work"
        stop
    endif

    !flux-shell densities: needed for 1D updates; in the Phi1 mode only as a diagnostic (drift of the averages)
    one_d%boole_print_densities = (in%update_dimension.eq.1) .or. in%boole_phi1_only

    call calc_phi_elec_from_rho(i)

    phi_elec = phi_elec + ep%phi_elec_from_rho

    ! boole_keep_phi_elec=.true. prevents make_tetra_physics from overwriting phi_elec
    call make_tetra_physics(coord_system, ipert, boole_keep_phi_elec=.true.)

end subroutine perform_electric_potential_update

function calc_quasineutrality_mismatch() result(mismatch)

    !Volume-weighted relative charge imbalance sum|n_e-n_i|V / sum(n_e+n_i)V (species 1 = ions,
    !2 = electrons), over the flux shells (one_d%densities) for 1D updates and over the prisms for
    !3D updates, which also sees imbalances within flux surfaces. Equals the volume average of
    !|n_s - n_mean| / n_mean, so it is robust against Monte Carlo noise in single cells and
    !against the nearly empty edge cells, where pointwise relative deviations blow up.

    use gorilla_applets_types_mod, only: g, one_d, in, output
    use constants, only: pi

    real(dp) :: mismatch, numer, denom

    one_d%mismatch_noise = 0.0_dp
    if (in%update_dimension.eq.1) then
        numer = sum(abs(one_d%densities(:,1) - one_d%densities(:,2)) * g%s_shell_volumes)
        denom = sum((one_d%densities(:,1) + one_d%densities(:,2)) * g%s_shell_volumes)
        !expected value of numer/denom from noise alone: <|x|> = sqrt(2/pi)*sigma for Gaussian x
        if (allocated(one_d%sigma) .and. (denom > 0.0_dp)) one_d%mismatch_noise = sqrt(2.0_dp/pi) &
            *sum(sqrt(one_d%sigma(:,1)**2 + one_d%sigma(:,2)**2) * g%s_shell_volumes)/denom
    elseif (in%boole_phi1_only) then
        call calc_insurface_mismatch(numer, denom)
    else
        numer = sum(abs(real(output%prism_moments(1,:,1)) - real(output%prism_moments(1,:,2))) * output%prism_volumes)
        denom = sum((real(output%prism_moments(1,:,1)) + real(output%prism_moments(1,:,2))) * output%prism_volumes)
    endif

    if (denom > 0.0_dp) then
        mismatch = numer / denom
    else
        mismatch = 0.0_dp
    endif

end function calc_quasineutrality_mismatch

subroutine calc_insurface_mismatch(numer, denom)

    !Phi1 mode: charge imbalance within the flux surfaces, on the cells of the 3D update (the hexahedra that
    !share one contributing vertex). For each cell c in shell s: x_c = (n_i - n_e)_c - <n_i - n_e>_s; the
    !mismatch is sum_c |x_c| V_c / sum_c (n_i + n_e)_c V_c. Also prints the volume-rms relative variation of
    !each species within the surfaces, (n_c - <n>_s)/<n>_s, which at Phi1 = 0 is the ion pattern alone.

    use gorilla_applets_types_mod, only: g, output
    use tetra_grid_mod, only: nvert
    use tetra_grid_settings_mod, only: grid_size

    real(dp), intent(out) :: numer, denom
    integer :: ih, is, v, ns, ntheta, species
    real(dp), dimension(:,:), allocatable :: nv_cell        !(nvert, 2) density*volume per cell
    integer, dimension(:), allocatable :: shell_of_cell
    real(dp), dimension(grid_size(1),2) :: nv_shell
    real(dp), dimension(grid_size(1)) :: v_shell
    real(dp) :: x, rms(2), vtot, nbar

    ns = grid_size(1)
    ntheta = grid_size(3)
    allocate(nv_cell(nvert,2), shell_of_cell(nvert))
    nv_cell = 0.0_dp
    shell_of_cell = 0
    nv_shell = 0.0_dp
    v_shell = 0.0_dp
    do ih = 1, size(g%hexa_to_vert)
        v = g%hexa_to_vert(ih)
        if (v.le.0) cycle
        is = mod((ih-1)/ntheta, ns) + 1
        do species = 1,2
            x = real(output%prism_moments(1,2*ih-1,species))*output%prism_volumes(2*ih-1) + &
                real(output%prism_moments(1,2*ih,species))*output%prism_volumes(2*ih)
            nv_cell(v,species) = nv_cell(v,species) + x
            nv_shell(is,species) = nv_shell(is,species) + x
        enddo
        v_shell(is) = v_shell(is) + output%prism_volumes(2*ih-1) + output%prism_volumes(2*ih)
        shell_of_cell(v) = is     !both shells of a cell pair: the outer one labels it (same pair -> same mean)
    enddo
    !a cell spans the shell pair (js-1, js): use the mean over the pair
    do is = 2, ns, 2
        nv_shell(is,:) = nv_shell(is,:) + nv_shell(is-1,:)
        v_shell(is) = v_shell(is) + v_shell(is-1)
        nv_shell(is-1,:) = nv_shell(is,:)
        v_shell(is-1) = v_shell(is)
    enddo

    numer = 0.0_dp
    denom = 0.0_dp
    rms = 0.0_dp
    vtot = 0.0_dp
    do v = 1, nvert
        is = shell_of_cell(v)
        if (is.le.0) cycle   !separate test: Fortran does not short-circuit .or.
        if ((g%vol_vert(v).le.0.0_dp) .or. (v_shell(is).le.0.0_dp)) cycle
        x = (nv_cell(v,1) - nv_cell(v,2)) - (nv_shell(is,1) - nv_shell(is,2))/v_shell(is)*g%vol_vert(v)
        numer = numer + abs(x)
        denom = denom + nv_cell(v,1) + nv_cell(v,2)
        do species = 1,2
            nbar = nv_shell(is,species)/v_shell(is)
            if (nbar.gt.0.0_dp) rms(species) = rms(species) + g%vol_vert(v)*(nv_cell(v,species)/g%vol_vert(v)/nbar - 1.0_dp)**2
        enddo
        vtot = vtot + g%vol_vert(v)
    enddo
    if (vtot.gt.0.0_dp) rms = sqrt(rms/vtot)
    print*, 'Phi1 mode: volume-rms relative density variation within the flux surfaces: ions ', rms(1), &
            ', electrons ', rms(2)

end subroutine calc_insurface_mismatch

subroutine calc_phi_elec_from_rho(i)

    use gorilla_applets_types_mod, only: in, ep, start, output, exit_data, g
    use constants, only: ev2erg, eps, echarge
    use tetra_grid_mod, only: nvert, verts_sthetaphi
    use tetra_grid_settings_mod, only: grid_size
    use scef_target_profiles_mod, only: target_density, target_ion_temperature, target_electron_temperature, &
                                        rad_from_s

    integer, intent(in) :: i
    integer :: v, k
    real(dp) :: rad, T_i, T_e, f

    ep%rho_flux_layer = 0
    ep%rho_vert = 0

    ep%phi_elec_from_rho = 0
    if (i.gt.0) then
        ep%average_abs_phi_elec_from_rho(i) = 0
        ep%total_tracing_time(i) = sum(exit_data%t_confined(1:in%num_particles, 1:2))   !both species, all particles
    endif

    !rho on all vertices: from flux-shell averages (1D) or from the charge per hexahedron (3D)
    if (in%update_dimension.eq.1) then
        call calc_average_charge_density_per_flux_layer(i)
        call calc_rho_on_vertices
    else
        if (in%boole_phi1_only) call calc_average_charge_density_per_flux_layer(i)   !diagnostic shell densities
        call calc_rho_on_vertices_3d
    endif

    ! if (i.eq.1) ep%mean_abs_rho_at_first_update = sum(abs(ep%rho_vert))/size(ep%rho_vert)

    ! if (ep%mean_abs_rho_at_first_update.gt.eps**2) then
    !     factor = in%energy_eV*ev2erg/echarge/ep%mean_abs_rho_at_first_update
    ! else
    !     factor = 1.0_dp
    ! endif


    !Local factor T_h/(e^2 n) at the target profiles, with the harmonic mean T_h = 2*T_i*T_e/(T_i+T_e):
    !twice the linearised Boltzmann response 1/(e^2 n (1/T_i+1/T_e)) of both species, so it reduces to the
    !former T/(n_0*e^2) = 4*pi*r_D^2 for uniform T_i = T_e
    do v = 1, nvert
        rad = rad_from_s(verts_sthetaphi(1,v))
        T_i = target_ion_temperature(rad)
        T_e = target_electron_temperature(rad)
        ep%phi_elec_from_rho(v) = ep%rho_vert(v)*2.0_dp*T_i*T_e/(T_i+T_e)*ev2erg/(echarge**2*target_density(rad))
    enddo

    !under-relaxation against overshooting (potential_relaxation_factor, default 1/3), either global or
    !per flux surface (boole_adaptive_relaxation: average of the factors of the two adjacent shells)
    if (in%boole_adaptive_relaxation) then
        call update_shell_relaxation_factors
        do k = 1, grid_size(1)+1
            f = 0.5_dp*(ep%relaxation_factor_shell(max(k-1,1)) + ep%relaxation_factor_shell(min(k,grid_size(1))))
            ep%phi_elec_from_rho(g%vertices_per_flux_surface(k,:)) = ep%phi_elec_from_rho(g%vertices_per_flux_surface(k,:))*f
        enddo
    elseif (.not.in%boole_static_ne) then
        ep%phi_elec_from_rho = ep%phi_elec_from_rho*in%potential_relaxation_factor
    endif

    !if (i.gt.0) ep%phi_elec_from_rho = ep%phi_elec_from_rho/sqrt(dble(i))

    ! ep%phi_elec_from_rho = ep%phi_elec_from_rho*(3.5d3*1.6022d-12/4.8032d-10)/maxval(abs(ep%phi_elec_from_rho))
    ! if (i.gt.1) ep%phi_elec_from_rho=0
    ! print*, 'maximum phi is', maxval(ep%phi_elec_from_rho), 'minimum phi is', minval(ep%phi_elec_from_rho)

end subroutine calc_phi_elec_from_rho

subroutine update_shell_relaxation_factors

    !Adaptive relaxation per flux shell. The relative charge imbalance x = (Z n_i - n_e)/(Z n_i + n_e)
    !responds to the last potential step, made with factor f, as x_new = (1 - c) x_old. The step that
    !would have removed x_old completely has the factor f/c, so the next factor is 0.8 f/c (slightly
    !under-relaxed against noise): c > 1 (x changed sign, overshoot) reduces f, c < 1 (x kept its sign)
    !raises it. Only shells whose previous imbalance is above 3x its noise level are adapted, by at most
    !a factor 4 down or 2 up per update, within [0.01, 1]; the factors are then smoothed over neighbouring
    !shells (1-2-1), because the potential step of one shell moves the markers of its neighbours too.

    use gorilla_applets_types_mod, only: in, ep, one_d, start
    use tetra_grid_settings_mod, only: grid_size
    use constants, only: echarge

    integer :: ns, n
    real(dp) :: Z, c, f_new
    real(dp), dimension(grid_size(1)) :: imbalance, noise, f

    n = grid_size(1)
    if (.not.allocated(ep%relaxation_factor_shell)) then
        allocate(ep%relaxation_factor_shell(n), ep%imbalance_prev(n), ep%imbalance_noise_prev(n))
        ep%relaxation_factor_shell = in%potential_relaxation_factor
    endif

    Z = start%particle_charge(1)/echarge
    imbalance = 0.0_dp
    noise = 0.0_dp
    do ns = 1, n
        if (Z*one_d%densities(ns,1) + one_d%densities(ns,in%n_species) .le. 0.0_dp) cycle
        imbalance(ns) = (Z*one_d%densities(ns,1) - one_d%densities(ns,in%n_species)) &
                        /(Z*one_d%densities(ns,1) + one_d%densities(ns,in%n_species))
        noise(ns) = sqrt((Z*one_d%sigma(ns,1))**2 + one_d%sigma(ns,in%n_species)**2) &
                    /(Z*one_d%densities(ns,1) + one_d%densities(ns,in%n_species))
    enddo

    if (ep%boole_have_imbalance_prev) then
        f = ep%relaxation_factor_shell
        do ns = 1, n
            if (abs(ep%imbalance_prev(ns)) .le. 3.0_dp*ep%imbalance_noise_prev(ns)) cycle
            c = 1.0_dp - imbalance(ns)/ep%imbalance_prev(ns)
            if (c .gt. 0.1_dp) then
                f_new = 0.8_dp*ep%relaxation_factor_shell(ns)/c
            else
                f_new = 2.0_dp*ep%relaxation_factor_shell(ns)
            endif
            f_new = min(max(f_new, 0.25_dp*ep%relaxation_factor_shell(ns)), 2.0_dp*ep%relaxation_factor_shell(ns))
            f(ns) = min(max(f_new, 0.01_dp), 1.0_dp)
        enddo
        ep%relaxation_factor_shell(1) = (2.0_dp*f(1) + f(2))/3.0_dp
        do ns = 2, n-1
            ep%relaxation_factor_shell(ns) = 0.25_dp*(f(ns-1) + 2.0_dp*f(ns) + f(ns+1))
        enddo
        ep%relaxation_factor_shell(n) = (f(n-1) + 2.0_dp*f(n))/3.0_dp
    endif

    ep%imbalance_prev = imbalance
    ep%imbalance_noise_prev = noise
    ep%boole_have_imbalance_prev = .true.
    print*, 'adaptive relaxation factors per shell: min ', minval(ep%relaxation_factor_shell), &
            ', max ', maxval(ep%relaxation_factor_shell)

end subroutine update_shell_relaxation_factors

subroutine read_restart_phi

    !Start from the 1D potential of an earlier run (restart_phi_file, as written by print_data:
    !one value per flux surface, grid_size(1)+1 lines) instead of the initial potential.

    use gorilla_applets_types_mod, only: in, g
    use tetra_grid_settings_mod, only: grid_size
    use tetra_physics_mod, only: make_tetra_physics, phi_elec, coord_system
    use field_mod, only: ipert

    integer :: k, file_id, ios
    real(dp) :: phi_surface

    open(newunit = file_id, file = trim(in%restart_phi_file), status = 'old', action = 'read', iostat = ios)
    if (ios.ne.0) then
        print*, 'Error: cannot open restart_phi_file ', trim(in%restart_phi_file)
        stop
    endif
    do k = 1, grid_size(1)+1
        read(file_id, *, iostat = ios) phi_surface
        if (ios.ne.0) then
            print*, 'Error: restart_phi_file ', trim(in%restart_phi_file), ' has fewer than grid_size(1)+1 values'
            stop
        endif
        phi_elec(g%vertices_per_flux_surface(k,:)) = phi_surface
    enddo
    close(file_id)

    call make_tetra_physics(coord_system, ipert, boole_keep_phi_elec=.true.)
    print*, 'restart: electric potential read from ', trim(in%restart_phi_file)

end subroutine read_restart_phi

subroutine read_restart_phi_3d

    !Start from the full 3D potential of an earlier 3D run (restart_phi_3d_file = a
    !phi_elec_after_electric_potential_update_*_*.dat, one value per vertex). Replaces restart_phi_file.

    use gorilla_applets_types_mod, only: in
    use tetra_grid_mod, only: nvert
    use tetra_physics_mod, only: make_tetra_physics, phi_elec, coord_system
    use field_mod, only: ipert

    integer :: v, file_id, ios

    open(newunit = file_id, file = trim(in%restart_phi_3d_file), status = 'old', action = 'read', iostat = ios)
    if (ios.ne.0) then
        print*, 'Error: cannot open restart_phi_3d_file ', trim(in%restart_phi_3d_file)
        stop
    endif
    do v = 1, nvert
        read(file_id, *, iostat = ios) phi_elec(v)
        if (ios.ne.0) then
            print*, 'Error: restart_phi_3d_file ', trim(in%restart_phi_3d_file), ' has fewer than nvert values'
            stop
        endif
    enddo
    close(file_id)

    call make_tetra_physics(coord_system, ipert, boole_keep_phi_elec=.true.)
    print*, 'restart: 3D electric potential read from ', trim(in%restart_phi_3d_file)

end subroutine read_restart_phi_3d

subroutine calc_average_charge_density_per_flux_layer(i)

    use gorilla_applets_types_mod, only:  g, output, ep, in, start, one_d, weights
    use tetra_grid_mod, only: nvert, verts_sthetaphi
    use tetra_grid_settings_mod, only: grid_size
    use constants, only: echarge
    use marker_distribution_mod, only: linear_profile_factor
    use scef_target_profiles_mod, only: target_density, edge_buffer_weight, rad_from_s

    integer, intent(in) :: i
    integer :: ns, j, species, ind_prism, n_species
    real(dp), dimension(:), allocatable :: electron_densities
    real(dp) :: s, electron_density_factor, factor_from_ion_weights, w, target_shell

    n_species = in%n_species

    allocate(electron_densities(grid_size(1)))
    if (one_d%boole_print_densities) then
        if (.not.allocated(one_d%densities)) allocate(one_d%densities(grid_size(1),in%n_species))
        one_d%densities = 0.0_dp
    endif

    !If in%boole_static_ne compute electron_densities
    if (in%boole_static_ne) then
        do ns = 1,grid_size(1)
            s = (verts_sthetaphi(1, grid_size(3)*(ns-1)+1) + verts_sthetaphi(1,grid_size(3)*ns+1))/2.0_dp
            electron_densities(ns) = in%density*linear_profile_factor(s)
        enddo
    endif

    if (in%boole_static_ne) then
        n_species = in%n_species-1
        if (in%boole_linear_density_simulation) then
            electron_density_factor = 1.0d0
        else
            factor_from_ion_weights = sum(weights%w(:,1))/(in%num_particles*in%density*sum(output%prism_volumes(:)))
            electron_density_factor = in%density/(sum(electron_densities*g%s_shell_volumes)/sum(g%s_shell_volumes))*&
                                      factor_from_ion_weights
        endif
    endif

    do ns = 1,grid_size(1)
        s = (verts_sthetaphi(1, grid_size(3)*(ns-1)+1) + verts_sthetaphi(1,grid_size(3)*ns+1))/2.0_dp
        do j = 1, grid_size(2)*grid_size(3)*2
            ind_prism = g%prisms_per_flux_tube(ns,j)
            do species = 1,n_species
                ep%rho_flux_layer(ns) = ep%rho_flux_layer(ns) + real(output%prism_moments(1,ind_prism,species))* &
                                        output%prism_volumes(ind_prism)*start%particle_charge(species)
                if (one_d%boole_print_densities) one_d%densities(ns,species) = one_d%densities(ns,species) + &
                                                    real(output%prism_moments(1,ind_prism,species))*output%prism_volumes(ind_prism)
            enddo
            if (in%boole_static_ne) then
                ep%rho_flux_layer(ns) = ep%rho_flux_layer(ns) + electron_density_factor*electron_densities(ns)*&
                                        output%prism_volumes(ind_prism)*(-echarge)
                                        !*ep%total_tracing_time(i)/(in%num_particles*in%time_step)
                if (one_d%boole_print_densities) one_d%densities(ns,in%n_species) = one_d%densities(ns,in%n_species) + &
                                                 electron_density_factor*electron_densities(ns)*output%prism_volumes(ind_prism)
                                                 !*ep%total_tracing_time(i)/(in%num_particles*in%time_step)
            endif
        enddo
        ep%rho_flux_layer(ns) = ep%rho_flux_layer(ns)/g%s_shell_volumes(ns)
        if (one_d%boole_print_densities) one_d%densities(ns,:) = one_d%densities(ns,:)/g%s_shell_volumes(ns)
    enddo

    !Statistical error of the shell densities from the per-marker contributions c_m: n = K*sum_m c_m, so
    !sigma^2 = K^2*(sum_m c_m^2 - (sum_m c_m)^2/N) with K = n/sum_m c_m (prescribed electrons: 0)
    if (one_d%boole_print_densities) then
        if (.not.allocated(one_d%sigma)) allocate(one_d%sigma(grid_size(1),in%n_species))
        one_d%sigma = 0.0_dp
        if (allocated(one_d%marker_sum)) then
            do species = 1,n_species
                do ns = 1,grid_size(1)
                    if (one_d%marker_sum(ns,species).gt.0.0_dp) one_d%sigma(ns,species) = &
                        one_d%densities(ns,species)/one_d%marker_sum(ns,species) &
                        *sqrt(max(one_d%marker_sum_sq(ns,species) - one_d%marker_sum(ns,species)**2/in%num_particles, 0.0_dp))
                enddo
            enddo
        endif
    endif

    !Outer buffer: blend each species' shell density into the (quasineutral) target, with the weight at
    !the outer edge of the shell, so the outermost shell is exactly the target and carries no charge
    if (in%edge_buffer_width.gt.0.0_dp) then
        do ns = 1,grid_size(1)
            w = edge_buffer_weight(rad_from_s(g%s_vertices(ns+1)), in%edge_buffer_width)
            if (w.eq.0.0_dp) cycle
            target_shell = 0.5_dp*(target_density(rad_from_s(g%s_vertices(ns))) + &
                                   target_density(rad_from_s(g%s_vertices(ns+1))))
            one_d%densities(ns,1) = (1.0_dp-w)*one_d%densities(ns,1) + w*target_shell
            one_d%densities(ns,in%n_species) = (1.0_dp-w)*one_d%densities(ns,in%n_species) &
                                               + w*target_shell*start%particle_charge(1)/echarge
            ep%rho_flux_layer(ns) = start%particle_charge(1)*one_d%densities(ns,1) &
                                    + start%particle_charge(in%n_species)*one_d%densities(ns,in%n_species)
            one_d%sigma(ns,:) = (1.0_dp-w)*one_d%sigma(ns,:)
        enddo
    endif

end subroutine calc_average_charge_density_per_flux_layer

subroutine calc_rho_on_vertices

    use tetra_grid_mod, only: nvert, verts_rphiz, verts_sthetaphi
    use tetra_grid_settings_mod, only: grid_size
    use gorilla_applets_types_mod, only: g, ep, in
    use tetra_physics_mod, only: tetra_physics, coord_system, mag_axis_R0, mag_axis_Z0
    use constants, only: pi

    integer :: ns
    real(dp) :: value_to_be_set
    real(dp) :: rho_surface_2, rho_surface_3, rho_surface_end_minus_1, rho_surface_end_minus_2
    real(dp) :: distance_a, distance_b, extrapolation_factor
    real(dp), dimension(grid_size(1)) :: delta_s
    real(dp), dimension(grid_size(1)+1) :: rho_per_flux_surface

    !compute delta s between consecutive flux surfaces
    do ns = 1,grid_size(1)
        if (coord_system.eq.2) then
            delta_s(ns) = (verts_sthetaphi(1,grid_size(3)*ns+1)-verts_sthetaphi(1,grid_size(3)*(ns-1)+1))
        else
            delta_s(ns) = sqrt((verts_rphiz(1,grid_size(3)*ns+1)-verts_rphiz(1,grid_size(3)*(ns-1)+1))**2 + &
                               (verts_rphiz(3,grid_size(3)*ns+1)-verts_rphiz(3,grid_size(3)*(ns-1)+1))**2)
        endif
    enddo

    !set rho on even flux surfaces: volume-weighted average of the two adjacent shells
    do ns = 2,grid_size(1),2
        value_to_be_set = (ep%rho_flux_layer(ns-1)*g%s_shell_volumes(ns-1) + ep%rho_flux_layer(ns)*g%s_shell_volumes(ns)) &
                          /(g%s_shell_volumes(ns-1) + g%s_shell_volumes(ns))
        !remove this line in the future >
        !value_to_be_set = -sin(dble(ns-1)/dble(grid_size(1))*pi)
        !value_to_be_set = dble(ns)/dble(grid_size(1))
        call fill_vector_parts_with_value(ep%rho_vert, g%vertices_per_flux_surface(ns,:), value_to_be_set)
        rho_per_flux_surface(ns) = value_to_be_set
    enddo

    !set rho on odd flux surfaces (without borders)
    do ns = 3,grid_size(1)-1,2
        value_to_be_set = (rho_per_flux_surface(ns-1)*delta_s(ns) + rho_per_flux_surface(ns+1)*delta_s(ns-1))/ &
                          (delta_s(ns-1)+delta_s(ns))
        call fill_vector_parts_with_value(ep%rho_vert, g%vertices_per_flux_surface(ns,:), value_to_be_set)
        rho_per_flux_surface(ns) = value_to_be_set
    enddo

    !set rho on first flux surface
    value_to_be_set = rho_per_flux_surface(2) + (rho_per_flux_surface(2)-rho_per_flux_surface(3))*(delta_s(1)/delta_s(2))
    call fill_vector_parts_with_value(ep%rho_vert, g%vertices_per_flux_surface(1,:), value_to_be_set)
    rho_per_flux_surface(1) = value_to_be_set

    if (mod(grid_size(1),2).eq.1) then !there is an odd number of flux surfaces and the last but one flux surface has to be set
        value_to_be_set = rho_per_flux_surface(grid_size(1)-1) + (delta_s(grid_size(1)-1)/delta_s(grid_size(1)-2))* &
                         (rho_per_flux_surface(grid_size(1)-1)-rho_per_flux_surface(grid_size(1)-2))
        call fill_vector_parts_with_value(ep%rho_vert, g%vertices_per_flux_surface(grid_size(1),:), value_to_be_set)
        rho_per_flux_surface(grid_size(1)) = value_to_be_set
    endif

    !set rho on last flux surface
    value_to_be_set = rho_per_flux_surface(grid_size(1)) + (delta_s(grid_size(1))/delta_s(grid_size(1)-1))* &
                     (rho_per_flux_surface(grid_size(1))-rho_per_flux_surface(grid_size(1)-1))
    if (in%edge_buffer_width.gt.0.0_dp) then
        value_to_be_set = ep%rho_flux_layer(grid_size(1))   !the outermost shell is the target: no charge
    elseif (.not.in%boole_static_ne) then
        value_to_be_set = -sum(ep%rho_flux_layer*g%s_shell_volumes)/sum(g%s_shell_volumes)
    endif
    call fill_vector_parts_with_value(ep%rho_vert, g%vertices_per_flux_surface(grid_size(1)+1,:), value_to_be_set)
    rho_per_flux_surface(grid_size(1)+1) = value_to_be_set

end subroutine calc_rho_on_vertices

subroutine calc_rho_on_vertices_3d

    !3D counterpart of calc_rho_on_vertices. Output: the charge density ep%rho_vert on every vertex.
    !1) Contributing vertices (even index in s, theta and phi; see initialize_3d_update_grid) get the
    !   volume-averaged charge density of their hexahedra, sum(rho*V)/vol_vert.
    !2) All other vertices are interpolated linearly, one direction after another: theta, then phi
    !   (uniform spacing, periodic), then s (weighted with the s-spacings). As in the 1D update, surface 1
    !   is extrapolated, the outer surface gets the boundary value -<rho>_V (volume average over the whole
    !   domain) and, for an odd number of shells, surface ns is extrapolated.

    use gorilla_applets_types_mod, only: g, ep, in, output, start
    use tetra_grid_settings_mod, only: grid_size

    integer :: ns, nphi, ntheta, ih, species, js, jtheta, jphi, js_last_even, is
    real(dp) :: charge_times_volume, total_charge
    real(dp), dimension(grid_size(1)) :: ds, shell_charge, shell_volume
    real(dp), dimension(:,:,:), allocatable :: rho   !(theta, s, phi): same memory order as the vertex index

    ns = grid_size(1)
    nphi = grid_size(2)
    ntheta = grid_size(3)
    js_last_even = ns - mod(ns,2)
    ds = g%s_vertices(2:ns+1) - g%s_vertices(1:ns)

    !Phi1 mode: mean charge density of every flux shell, removed from its hexahedra below, so that only the
    !variation within the flux surfaces drives the update (the flux-surface part Phi0 stays fixed)
    shell_charge = 0.0_dp
    shell_volume = 0.0_dp
    if (in%boole_phi1_only) then
        do ih = 1, size(g%hexa_to_vert)
            is = mod((ih-1)/ntheta, ns) + 1
            do species = 1, in%n_species
                shell_charge(is) = shell_charge(is) + start%particle_charge(species) * &
                    (real(output%prism_moments(1,2*ih-1,species))*output%prism_volumes(2*ih-1) + &
                     real(output%prism_moments(1,2*ih,species))*output%prism_volumes(2*ih))
            enddo
            shell_volume(is) = shell_volume(is) + output%prism_volumes(2*ih-1) + output%prism_volumes(2*ih)
        enddo
        where (shell_volume.gt.0.0_dp) shell_charge = shell_charge/shell_volume
    endif

    !1) Contributing vertices
    ep%rho_vert = 0.0_dp
    total_charge = 0.0_dp
    do ih = 1, size(g%hexa_to_vert)
        charge_times_volume = 0.0_dp
        do species = 1, in%n_species
            charge_times_volume = charge_times_volume + start%particle_charge(species) * &
                (real(output%prism_moments(1,2*ih-1,species))*output%prism_volumes(2*ih-1) + &
                 real(output%prism_moments(1,2*ih,species))*output%prism_volumes(2*ih))
        enddo
        if (in%boole_phi1_only) then
            is = mod((ih-1)/ntheta, ns) + 1
            charge_times_volume = charge_times_volume - shell_charge(is) * &
                (output%prism_volumes(2*ih-1) + output%prism_volumes(2*ih))
        endif
        total_charge = total_charge + charge_times_volume
        if (g%hexa_to_vert(ih).gt.0) ep%rho_vert(g%hexa_to_vert(ih)) = ep%rho_vert(g%hexa_to_vert(ih)) + charge_times_volume
    enddo
    where (g%vol_vert.gt.0.0_dp) ep%rho_vert = ep%rho_vert/g%vol_vert

    rho = reshape(ep%rho_vert, [ntheta, ns+1, nphi])

    !2a) Odd theta on the contributing (s, phi) positions: mean of the two theta-neighbours (periodic)
    do jphi = 2, nphi, 2
        do js = 2, js_last_even, 2
            do jtheta = 1, ntheta-1, 2
                rho(jtheta,js,jphi) = 0.5_dp*(rho(modulo(jtheta-2,ntheta)+1,js,jphi) + rho(jtheta+1,js,jphi))
            enddo
        enddo
    enddo

    !2b) Odd phi on the contributing s-surfaces: mean of the two phi-neighbours (periodic)
    do jphi = 1, nphi-1, 2
        do js = 2, js_last_even, 2
            rho(:,js,jphi) = 0.5_dp*(rho(:,js,modulo(jphi-2,nphi)+1) + rho(:,js,jphi+1))
        enddo
    enddo

    !2c) s-direction: odd inner surfaces interpolated, surface 1 extrapolated, outer boundary value
    do js = 3, js_last_even-1, 2
        rho(:,js,:) = (rho(:,js-1,:)*ds(js) + rho(:,js+1,:)*ds(js-1))/(ds(js-1) + ds(js))
    enddo
    rho(:,1,:) = rho(:,2,:) + (rho(:,2,:) - rho(:,3,:))*(ds(1)/ds(2))
    if (mod(ns,2).eq.1) rho(:,ns,:) = rho(:,ns-1,:) + (rho(:,ns-1,:) - rho(:,ns-2,:))*(ds(ns-1)/ds(ns-2))
    rho(:,ns+1,:) = -total_charge/sum(output%prism_volumes)   !Phi1 mode: total_charge = 0 up to round-off
    if (in%boole_phi1_only) rho(:,ns+1,:) = 0.0_dp               !no Phi1 step on the boundary

    ep%rho_vert = reshape(rho, [size(ep%rho_vert)])

end subroutine calc_rho_on_vertices_3d

subroutine print_data(i, source_step)

    use gorilla_applets_types_mod, only: c, output, grid_t, in, ep, exit_data, counter, s, one_d, filenames, g
    use tetra_physics_mod, only: phi_elec
    use tetra_grid_settings_mod, only: grid_size
    use tetra_physics_mod, only: tetra_physics

    integer, intent(in) :: i, source_step
    integer :: ep_unit, ed_unit, pe_unit, id_unit, l_unit, ef_unit, s_unit, one_d_unit, j, species, k
    character(len=100) :: filename_ep, filename_ed, tag, filename_phi_elec, filename_phi_elec_1d, filename_ion_densities, &
                          filename_lost, filename_ef, filename_s, filename_1d
    character(len=32) :: i_str, source_step_str
    logical :: boole_1d_output

    boole_1d_output = (in%update_dimension.eq.1)

    if (i.eq.1 .and. source_step.eq.1) then
        filename_ef = filenames%electric_field
        open(newunit = ef_unit, file = filename_ef)
        do j = 1,grid_size(1)
            write(ef_unit,*) tetra_physics((j-1)*6*grid_size(2)+1)%Er_mod
        enddo
        close(ef_unit)
    endif

    filename_lost = 'number_of_lost_particles.dat'   !removed at startup by delete_scef_output_files
    open(newunit = l_unit, file = filename_lost,position = 'append')
    write(l_unit,*) source_step, i, counter%lost_particles
    close(l_unit)

    write(i_str, '(I0)') i
    write(source_step_str, '(I0)') source_step
    tag = trim(source_step_str) // '_' // trim(i_str)

    if (one_d%boole_print_densities.eqv..true.) then
        filename_1d = 'one_d_densities' // trim(tag) // '.dat'
        open(newunit = one_d_unit, file = filename_1d)
        do j = 1,grid_size(1)
            write(one_d_unit,*) one_d%densities(j,:)
        enddo
        close(one_d_unit)
    endif

    filename_ep = 'rho_per_vertex_during_electric_potential_update_' // trim(tag) // '.dat'
    if (.not.boole_1d_output) then
        open(newunit = ep_unit, file = filename_ep)
        write(ep_unit,'(ES20.10E4)') ep%rho_vert
        close(ep_unit)
    endif

    ! filename_s = 's_statistics_after_electric_potential_update' // trim(tag) // '.dat'
    ! k = size(s%time)
    ! open(newunit = s_unit, file = filename_s)
    ! do j = 1,k
    !     write(s_unit,*) s%time(j), s%delta_s(j), s%delta_s_squared(j), s%check(j)
    ! enddo
    ! close(s_unit)

    if (boole_1d_output) then
        filename_phi_elec_1d = 'phi_elec_1d_' // trim(tag) // '.dat'
        open(newunit = pe_unit, file = filename_phi_elec_1d)
        do k = 1, grid_size(1)+1
            write(pe_unit,'(ES20.10E4)') phi_elec(g%vertices_per_flux_surface(k, 1))
        enddo
        close(pe_unit)
    endif

    if (boole_1d_output .and. allocated(ep%relaxation_factor_shell)) then
        open(newunit = pe_unit, file = 'relaxation_factor_' // trim(tag) // '.dat')
        do k = 1, grid_size(1)
            write(pe_unit,*) ep%relaxation_factor_shell(k), ep%imbalance_prev(k), ep%imbalance_noise_prev(k)
        enddo
        close(pe_unit)
    endif

    if (.not.boole_1d_output) then
        filename_phi_elec = 'phi_elec_after_electric_potential_update_' // trim(tag) // '.dat'
        open(newunit = pe_unit, file = filename_phi_elec)
        write(pe_unit,'(ES20.10E4)') phi_elec
        close(pe_unit)

        filename_ion_densities = 'ion_densities_after_electric_potential_update_' // trim(tag) // '.dat'
        open(newunit = id_unit, file = filename_ion_densities)
        write(id_unit,'(ES20.10E4)') real(output%prism_moments(1,:,1))
        close(id_unit)
    endif

    ! filename_ed = 'exit_data_' // trim(tag) // '.dat'
    ! open(newunit = ed_unit, file = filename_ed)
    ! do j=1,in%num_particles
    !     write(ed_unit,*) exit_data%t_confined(j,1), dble(exit_data%integration_step(j,1)), exit_data%x(:,j,1)
    ! enddo
    ! ! do j=1,in%num_particles
    ! !     write(ed_unit,*) exit_data%t_confined(j,2), dble(exit_data%integration_step(j,2)), exit_data%x(:,j,2)
    ! ! enddo
    ! close(ed_unit)



    ep%average_abs_phi_elec_from_rho(i) = sum(abs(ep%phi_elec_from_rho))/size(ep%phi_elec_from_rho)

    print*, "source iteration ", source_step, ", electric potential update ", i, " complete."
    print*, "Average abs(Delta Phi) is ", ep%average_abs_phi_elec_from_rho(i)
    print*, "Maximum abs(Delta Phi) is ", maxval(abs(ep%phi_elec_from_rho))
    print*, "Total tracing time is ", ep%total_tracing_time(i)

end subroutine print_data

subroutine delete_scef_output_files

    !Single startup cleanup of the SCEF-specific outputs (the shared ones are handled by
    !unlink_files), so the writers can simply open their files and the working directory only
    !holds files of the current run. The per-iteration files (<name>_<source_step>_<i>.dat,
    !particle_source_<k>.dat) are removed by pattern: a shorter run would otherwise leave stale
    !higher-index files behind. number_of_lost_particles.dat is appended to during the run.
    !Keep this in sync with print_data above and write_particle_source in
    !utils_scef_particle_init_mod. Cached inputs such as A_and_B_species<k>.dat are deliberately kept.

    call execute_command_line('rm -f'                                                  // &
                              ' number_of_lost_particles.dat'                          // &
                              ' phi_elec_1d_*_*.dat'                                   // &
                              ' relaxation_factor_*_*.dat'                             // &
                              ' one_d_densities*_*.dat'                                // &
                              ' phi_elec_after_electric_potential_update_*.dat'        // &
                              ' ion_densities_after_electric_potential_update_*.dat'   // &
                              ' rho_per_vertex_during_electric_potential_update_*.dat' // &
                              ' s_statistics_after_electric_potential_update*_*.dat'   // &
                              ' exit_data_*_*.dat'                                     // &
                              ' particle_source_*.dat')

end subroutine delete_scef_output_files

subroutine associate_flux_labels_with_tetrahedra_and_vertices

    use tetra_grid_settings_mod, only: grid_kind, grid_size
    use gorilla_applets_types_mod, only: g

    integer :: ns, ntheta, nphi, i, ind_prism, j, ind_vert

    ! if ((.not.grid_kind.eq.3).and.(.not.grid_kind.eq.4))  then
    !     print*, 'Error, flux labels can ony be associated with tetrahedra and vertices if grid_kind is either 3 or 4. &
    !              Program is terminated.'
    !     stop
    ! endif

    allocate(g%vertices_per_flux_surface(grid_size(1)+1,grid_size(2)*grid_size(3)))
    allocate(g%prisms_per_flux_tube(grid_size(1),grid_size(2)*grid_size(3)*2))
    allocate(g%shell_of_prism(grid_size(1)*grid_size(2)*grid_size(3)*2))

    !Fill vertices_per_flux_surface
    do ns = 1,grid_size(1)+1
        i = 1
        do nphi = 1,grid_size(2)
            do ntheta = 1,grid_size(3)
                ind_vert = (nphi-1)*(grid_size(1)+1)*grid_size(3) + (ns-1)*grid_size(3) + ntheta
                g%vertices_per_flux_surface(ns,i) = ind_vert
                i = i + 1
            enddo
        enddo
    enddo

    !Fill prisms_per_flux_tube
    do ns = 1,grid_size(1)
        i = 1
        do nphi = 1,grid_size(2)
            do ntheta = 1,grid_size(3)
                do j = 1,2 !count through prisms per hexahedron
                    ind_prism = (nphi-1)*grid_size(1)*grid_size(3)*2 + (ns-1)*grid_size(3)*2 + (ntheta-1)*2 + j
                    g%prisms_per_flux_tube(ns,i) = ind_prism
                    g%shell_of_prism(ind_prism) = ns
                    i = i + 1
                enddo
            enddo
        enddo
    enddo

end subroutine associate_flux_labels_with_tetrahedra_and_vertices

subroutine initialize_3d_update_grid

    !One-time setup for 3D potential updates (update_dimension = 3).
    !
    !Output (stored on g):
    !  g%hexa_to_vert(ih) : index of the vertex that hexahedron ih contributes its charge to,
    !                       or 0 if it contributes to no vertex (only the outermost shell when the
    !                       number of shells is odd; the outer boundary is set separately)
    !  g%vol_vert(iv)     : summed volume of all hexahedra contributing to vertex iv
    !                       (0 for vertices nobody contributes to)
    !With these, the volume-averaged charge at a contributing vertex iv is
    !  rho(iv) = sum over ih with hexa_to_vert(ih) = iv of rho(ih)*V(ih), divided by vol_vert(iv).
    !
    !Idea (as for 1D updates): the charge is assigned to every second vertex in each of the s-, theta-
    !and phi-directions only, and the remaining vertices are interpolated afterwards. With that choice
    !each hexahedron has exactly one contributing vertex among its eight corners (the corner with even
    !indices in all directions), so no charge is counted twice or left out. In s this reproduces the
    !1D grouping: surface 2k collects shells 2k-1 and 2k.
    !
    !Indexing: hexahedron ih = (iphi-1)*ns*ntheta + (is-1)*ntheta + itheta consists of prisms 2*ih-1, 2*ih
    !and tetrahedra 6*(ih-1)+1 ... 6*ih (see associate_flux_labels_with_tetrahedra_and_vertices). This is
    !verified against the grid connectivity, and the routine stops if it does not hold.

    use gorilla_applets_types_mod, only: g, output
    use tetra_grid_settings_mod, only: grid_size
    use tetra_grid_mod, only: nvert, ntetr, tetra_grid

    integer :: ns, nphi, ntheta, n_hexa, ih, is, itheta, iphi, js, jtheta, jphi, t, k, j
    integer, dimension(8) :: corners

    ns = grid_size(1)
    nphi = grid_size(2)
    ntheta = grid_size(3)
    n_hexa = ns*nphi*ntheta

    if ((mod(ntheta,2).ne.0) .or. (mod(nphi,2).ne.0)) then
        print*, 'Error: 3D potential updates (update_dimension = 3) need an even number of cells in theta and phi, &
                 &got n_theta = ', ntheta, ', n_phi = ', nphi
        stop
    endif
    if ((ntetr.ne.6*n_hexa) .or. (nvert.ne.ntheta*(ns+1)*nphi)) then
        print*, 'Error: 3D potential updates assume 6 tetrahedra per hexahedron and ntheta*(ns+1)*nphi vertices, &
                 &got ntetr = ', ntetr, ', nvert = ', nvert
        stop
    endif

    allocate(g%hexa_to_vert(n_hexa), g%vol_vert(nvert))
    g%vol_vert = 0.0_dp

    do iphi = 1,nphi
        do is = 1,ns
            do itheta = 1,ntheta
                ih = (iphi-1)*ns*ntheta + (is-1)*ntheta + itheta

                !Consistency check of the assumed ordering against the actual grid connectivity:
                !the vertices of the hexahedron's six tetrahedra must be exactly its eight corners
                k = 0
                do js = is, is+1
                    do jphi = iphi, iphi+1
                        do jtheta = itheta, itheta+1
                            k = k + 1
                            corners(k) = vertex_index(js, jtheta, jphi)
                        enddo
                    enddo
                enddo
                do t = 6*(ih-1)+1, 6*ih
                    do j = 1,4
                        if (.not.any(corners.eq.tetra_grid(t)%ind_knot(j))) then
                            print*, 'Error: tetrahedron ', t, ' is not part of hexahedron ', ih, &
                                    ' as assumed for 3D potential updates.'
                            stop
                        endif
                    enddo
                enddo

                !Contributing corner: even index in every direction. Theta and phi are periodic with an
                !even number of cells, so this corner never wraps around.
                js     = is     + mod(is,2)
                jtheta = itheta + mod(itheta,2)
                jphi   = iphi   + mod(iphi,2)
                if (js.gt.ns) then
                    g%hexa_to_vert(ih) = 0
                else
                    g%hexa_to_vert(ih) = vertex_index(js, jtheta, jphi)
                    g%vol_vert(g%hexa_to_vert(ih)) = g%vol_vert(g%hexa_to_vert(ih)) &
                                                     + output%prism_volumes(2*ih-1) + output%prism_volumes(2*ih)
                endif
            enddo
        enddo
    enddo

    !Every hexahedron counted exactly once (apart from the outermost shell for odd ns)
    if (mod(ns,2).eq.0) then
        if (abs(sum(g%vol_vert) - sum(output%prism_volumes)).gt.1.0d-10*sum(output%prism_volumes)) then
            print*, 'Error: volumes assigned for 3D potential updates do not add up to the total volume.'
            stop
        endif
    endif

contains

    integer function vertex_index(js, jtheta, jphi)
        !Vertex index with periodic wrap-around in theta and phi
        integer, intent(in) :: js, jtheta, jphi
        vertex_index = (mod(jphi-1,nphi))*(ns+1)*ntheta + (js-1)*ntheta + mod(jtheta-1,ntheta) + 1
    end function vertex_index

end subroutine initialize_3d_update_grid

subroutine calc_s_vertices

    use gorilla_applets_types_mod, only: g
    use tetra_grid_mod, only: verts_sthetaphi
    use tetra_grid_settings_mod, only: grid_size

    integer :: ns

    if (.not.allocated(g%s_vertices)) allocate(g%s_vertices(grid_size(1)+1))
    g%s_vertices = verts_sthetaphi(1, [(grid_size(3)*(ns-1)+1, ns=1,grid_size(1)+1)])

end subroutine calc_s_vertices

subroutine calc_s_shell_volumes

    use gorilla_applets_types_mod, only:  g, output
    use tetra_grid_settings_mod, only: grid_size

    integer :: ns, j, ind_prism

    allocate(g%s_shell_volumes(grid_size(1)))
    g%s_shell_volumes = 0.0_dp

    do ns = 1,grid_size(1)
        do j = 1, grid_size(2)*grid_size(3)*2
            ind_prism = g%prisms_per_flux_tube(ns,j)
            g%s_shell_volumes(ns) = g%s_shell_volumes(ns) + output%prism_volumes(ind_prism)
        enddo
    enddo

end subroutine calc_s_shell_volumes

subroutine fill_vector_parts_with_value(vector,indices,set_value)

    real(dp), dimension(:), intent(inout) :: vector
    integer, dimension(:), intent(in) :: indices
    real(dp), intent(in) :: set_value
    integer :: i, numel

    numel = size(indices)

    do i = 1,numel
        vector(indices(i)) = set_value
    enddo

end subroutine fill_vector_parts_with_value

end module utils_scef_electric_potential_mod
