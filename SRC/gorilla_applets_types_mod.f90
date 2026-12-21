module gorilla_applets_types_mod

    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use marker_distribution_mod, only: distribution_3d_t, distribution_1d_t

    implicit none

    type moment_specs_t
    logical :: boole_squared_moments
    integer, dimension(4) :: moments_selector
    integer :: n_moments
    integer :: n_triangles
    integer :: n_fourier_modes
    end type moment_specs_t

    type(moment_specs_t) :: moment_specs

    type output_t
    real(dp), dimension(:), allocatable :: prism_volumes
    real(dp), dimension(:), allocatable :: refined_prism_volumes
    real(dp), dimension(:), allocatable :: electric_potential
    real(dp), dimension(:), allocatable :: boltzmann_density
    real(dp), dimension(:), allocatable :: radial_flux
    complex(dp), dimension(:,:,:), allocatable :: tetr_moments
    complex(dp), dimension(:,:,:), allocatable :: prism_moments
    complex(dp), dimension(:,:,:), allocatable :: prism_moments_squared
    complex(dp), dimension(:,:,:), allocatable :: moments_in_frequency_space
    !In moments_in_frequency_space, third dimension is not particle species but fourier mode
    end type output_t

    type(output_t) :: output

    type start_t
    real(dp), dimension(:,:,:), allocatable :: x
    real(dp), dimension(:,:),   allocatable :: pitch
    real(dp), dimension(:,:),   allocatable :: energy
    real(dp), dimension(:,:),   allocatable :: jperp
    real(dp), dimension(:,:),   allocatable :: density    !physical density represented by each marker (defaults to in%density
                                                          !in the base applets, varies with the particle source in SCEF)
    real(dp), dimension(:),     allocatable :: particle_charge !used in self consistent electric field computation
    real(dp), dimension(:),     allocatable :: particle_mass !used in self consistent electric field computation
    real(dp), dimension(:),     allocatable :: cm_over_e !used in self consistent electric field computation
    real(dp), dimension(:),     allocatable :: v0 !This is the thermal velocity, not the particle velocity;
                                                  !used in self consistent electric field computation
    real(dp), dimension(:),     allocatable :: t !total tracing time
    real(dp)                                :: epsilon_max
    logical, dimension(:,:),    allocatable :: lost
    type(distribution_3d_t) :: dist_position  ! starting distribution in position space
    type(distribution_1d_t) :: dist_energy    ! starting distribution in energy
    type(distribution_1d_t) :: dist_lambda    ! starting distribution in pitch angle
    end type start_t

    type(start_t) :: start

    type counter_t
    integer :: lost_particles = 0
    integer :: lost_inside = 0
    integer(int64) :: tetr_pushings = 0
    integer :: phi_0_mappings = 0
    integer(int64) :: integration_steps = 0
    end type counter_t

    type(counter_t) :: counter

    type flux_t
    real(dp) :: poloidal_min
    real(dp) :: poloidal_max
    end type flux_t

    type(flux_t) :: flux

    type collisions_t
    real(dp), dimension(:,:,:,:), allocatable :: randcol
    real(dp), dimension(:,:), allocatable :: dens_mat
    real(dp), dimension(:,:), allocatable :: temp_mat
    real(dp), dimension(:,:), allocatable :: vpar_mat
    real(dp), dimension(:,:), allocatable :: efcolf_mat
    real(dp), dimension(:,:), allocatable :: velrat_mat
    real(dp), dimension(:,:), allocatable :: enrat_mat
    real(dp), dimension(:,:), allocatable :: efcolf_vert !collision coefficients at the mesh vertices (c%n, nvert),
    real(dp), dimension(:,:), allocatable :: velrat_vert !only for collision_background_mode = 2 (linear interpolation
    real(dp), dimension(:,:), allocatable :: enrat_vert  !inside the tetrahedron)
    real(dp), dimension(:), allocatable :: mass
    real(dp), dimension(:), allocatable :: charge_num
    real(dp), dimension(:), allocatable :: dens
    real(dp), dimension(:), allocatable :: temp
    integer :: randcoli = int(1.0d5)
    integer :: n !number of background species
    real(dp) :: maxcol = 0
    real(dp) :: weight_factor
    end type collisions_t

    type(collisions_t) :: c

    type input_t
    real(dp) :: time_step
    real(dp) :: energy_eV
    real(dp) :: n_particles
    real(dp) :: density
    logical  :: boole_squared_moments
    logical  :: boole_point_source
    logical  :: boole_collisions
    logical  :: boole_precalc_collisions
    logical  :: boole_refined_sqrt_g
    logical  :: boole_monoenergetic
    logical  :: boole_linear_density_simulation
    logical  :: boole_antithetic_variate
    logical  :: boole_linear_temperature_simulation
    integer  :: i_integrator_type
    integer  :: seed_option
    integer  :: num_particles
    logical  :: boole_write_vertex_indices
    logical  :: boole_write_vertex_coordinates
    logical  :: boole_write_prism_volumes
    logical  :: boole_write_refined_prism_volumes
    logical  :: boole_write_boltzmann_density
    logical  :: boole_write_electric_potential
    logical  :: boole_write_moments
    logical  :: boole_write_fourier_moments
    logical  :: boole_write_exit_data
    logical  :: boole_write_grid_data
    logical  :: boole_preserve_energy_and_momentum_during_collisions = .false.
    integer  :: n_background_density_updates = 0
    logical  :: boole_static_ne !used in self consistent electric field computation
    integer  :: n_species = 1 !used in self consistent electric field computation
    integer  :: n_electric_potential_updates !used in self consistent electric field computation
    integer  :: update_dimension = 1 !used in self consistent electric field computation
    logical  :: boole_calc_diffusion_coefficient !used in anomalous transport
    integer  :: i_scan_option = 0 !used in anomalous transport: 0=no scan, 1=scan over eps_Phi, 2=scan over n2, 3=scan over n3
    real(dp) :: anomalous_diffusion_coefficient   !anomalous diffusion coefficient in cm^2/s
    logical  :: boole_divertor_intersection !Used in divertor_heat_loads
    logical  :: boole_poincare_plot !Used in divertor_heat_loads
    logical  :: boole_eliminate_particles_outside_flux !Used in helical_core
    real(dp) :: flux_threshold_for_elimination !Used in helical_core (0=axis, 1=boundary)
    logical  :: boole_delta_f = .false. !Used in helical_core: use delta-f method for weights
    integer  :: n_poincare_mappings !Used in divertor_heat_loads
    integer  :: n_mappings_ignored !Used in divertor_heat_loads
    real(dp) :: lambda !Used in divertor_heat_loads
    integer  :: i_collision_mode = 1 !rmp_response_currents, self consistent electric field: stost iswmode (1=full, 4=pitch-angle only, 5=OU on v_par)
    integer  :: n_background_species = 2
    logical  :: boole_honest_tracing(2) !used in self consistent electric field: honest push (T) vs. random walk (F) per species
    logical  :: boole_recompute_D(2)    !used in self consistent electric field: recompute D per species (T) or reuse cached V_and_D_<species>.dat (F)
    integer  :: n_source_updates = 1                !used in self consistent electric field: outer source-tuning iterations
    logical  :: reduced_output = .false.            !used in self consistent electric field: write files only on the last EP update per source iteration
    real(dp) :: source_relaxation_factor = 1.0_dp   !used in self consistent electric field: alpha in S := S - alpha*(n - n_target)*factor_from_tracing_time
    real(dp) :: quasineutrality_tol = 0.0_dp        !used in self consistent electric field: early-exit tolerance on sum|n_e-n_i|V / sum(n_e+n_i)V (0 = off)
    integer  :: n_particles_diffusion = 40000       !used in self consistent electric field: test particles per flux surface in the diffusion calibration
    real(dp) :: diffusion_tau = -1.0_dp             !used in self consistent electric field: tracing time [s] of the diffusion calibration (<=0 = hardcoded per species)
    real(dp) :: potential_relaxation_factor = 1.0_dp/3.0_dp  !used in self consistent electric field: under-relaxation of the potential update (not for boole_static_ne)
    real(dp) :: ion_tracing_time_limit = -1.0_dp     !used in self consistent electric field: maximum tracing time [s] of honestly traced ions (<= 0: time_step)
    real(dp) :: thermodiffusion_coefficient = 0.0_dp !used in self consistent electric field: c = D12/D11 - 3/2 of the random walk, drift -c*D*d(ln T)/ds (0 = off; 3.5 in the 1/nu regime)
    logical  :: boole_adaptive_relaxation = .false. !used in self consistent electric field: per-shell relaxation factors adapted from the response of the charge imbalance (1D, starts at potential_relaxation_factor)
    character(len=256) :: restart_phi_file = ''    !used in self consistent electric field: phi_elec_1d_*_*.dat of an earlier run to start from (1D, '' = start from the initial potential)
    character(len=256) :: restart_source_file = '' !used in self consistent electric field: particle_source_*.dat of an earlier run to start from ('' = target density)
    real(dp) :: noise_tolerance_factor = 0.0_dp     !used in self consistent electric field: >0 stops potential updates / source steps once the mismatch / source residual is within this factor of their noise levels (0 = off)
    real(dp) :: diffusion_tau_collisions = -1.0_dp  !used in self consistent electric field: >0 sets the calibration tracing time on each flux surface to this many local collision times (overrides diffusion_tau)
    real(dp) :: edge_buffer_width = 0.0_dp          !used in self consistent electric field: width in r/a of the outer buffer where shell densities blend into the target (0 = off)
    real(dp) :: diffusion_scan_s0 = -1.0_dp         !used in self consistent electric field: >0 calibrates only the flux surface closest to this s and stops (<=0 = all surfaces, then SCEF)
    real(dp) :: diffusion_sigma_V_target = -1.0_dp  !used in self consistent electric field: >0 target statistical error [1/s] of the calibrated drift V; a surface whose error is larger is recalibrated with tau = 2D/(N sigma^2) (<=0 = off)
    real(dp) :: diffusion_max_spread_cells = 1.0_dp !used in self consistent electric field: cap of that longer tau, final spread sqrt(2 D tau) <= this many cell widths (<=0 = no cap)
    character(len=256) :: thermodiffusion_table_file = '' !used in self consistent electric field: table of c(s, -dPhi/ds) for the electron random walk, overrides thermodiffusion_coefficient ('' = off)
    logical  :: boole_measured_drift = .false.      !used in self consistent electric field: electron random walk with the measured calibration drift V and tabulated D (no fit), the calibration field replaced by the current one
    integer  :: recalibration_mode = 0 !used in self consistent electric field: redo the V,D calibration (boole_recompute_D species) in the current field: 0 never, 1 before every source step after the first, 2 before every potential update after the first
    integer  :: collision_background_mode = 0 !used in self consistent electric field: collision coefficients of the target background 0 per prism (staircase), 1 evaluated exactly at the particle position at every collision, 2 linearly interpolated inside the tetrahedron from the values at its 4 vertices
    integer  :: source_buffer_mode = 0 !used in self consistent electric field: 0 source in the outer buffer (or outer 10%) kept fixed; 1 updated like elsewhere with |S| capped
    real(dp) :: source_buffer_bound_factor = 2.0_dp !used in self consistent electric field: cap for source_buffer_mode 1 = factor * max |S| outside the buffer
    real(dp) :: drift_smoothing_width = 0.0_dp !used in self consistent electric field: >0 Gaussian width in s of the local linear smoothing of the measured V and D over the unbiased surfaces (r is formed afterwards) (boole_measured_drift; 0 = off)
    logical  :: boole_write_3d_update = .false. !used in self consistent electric field: write per potential update the prism densities, the 3D vertex charge and the unrelaxed 3D potential step (also for 1D updates)
    logical  :: boole_ion_electron_collisions = .true. !used in self consistent electric field and collisions without background updates: .false. switches off the collisions of ion test particles (species 1) with the background electrons
    real(dp) :: electron_tracing_time_limit = -1.0_dp !used in self consistent electric field: maximum tracing time [s] of honestly traced electrons (<= 0: time_step)
    real(dp) :: calibration_bias_tolerance = 0.02_dp !used in self consistent electric field: a calibrated surface counts as biased if more than this fraction of its test particles was mirrored at the axis or lost at the edge
    real(dp) :: rw_ghost_layer_width = 0.0_dp !used in self consistent electric field: >0 width in r/a of the outer ghost layer of the random walk (reservoir at the target density; walkers absorbed at its inner edge, inflow fitted so that the last inner shell is at the target; 0 = off)
    real(dp) :: ion_krook_rate = 0.0_dp !used in self consistent electric field: >0 maximum rate [1/s] of the soft (Krook) ion layer beyond the ghost-layer wall (honestly traced ions are removed there at the rate nu_K(s), ramped linearly from 0 at the wall to ion_krook_rate at half the layer, and refilled at nu_K*n_target; 0 = off)
    real(dp) :: diffusion_sigma_dphi_target = -1.0_dp !used in self consistent electric field: >0 per-surface target [volt] of the calibration error of V, expressed as the equivalent error of dPhi/d(r/a) of the walk's zero-flux density shape: sigma_V target = this*D/(T_e[eV]*2 r/a) (overrides diffusion_sigma_V_target; sigma(E_r) = this/a)
    real(dp) :: diffusion_max_particle_factor = 1.0_dp !used in self consistent electric field: where the spread cap stops the calibration time below what the sigma_V target needs, the second pass uses up to this factor times n_particles_diffusion test particles (1 = always n_particles_diffusion)
    logical :: boole_write_response_matrix = .false. !used in self consistent electric field: write per species and potential update the density produced by the markers born in each flux shell (response_matrix_species<k>_<src>_<upd>.dat), absolute (before the exit-time correction)
    end type input_t

    type(input_t) :: in

    type filenames_t
    character(len=100) :: exit_times
    character(len=100) :: poincare_maps
    character(len=100) :: prism_moments
    character(len=100) :: prism_moments_summed_squares
    character(len=100) :: vertex_coordinates
    character(len=100) :: vertex_indices
    character(len=100) :: prism_volumes
    character(len=100) :: fourier_moments
    character(len=100) :: refined_prism_volumes
    character(len=100) :: electric_potential
    character(len=100) :: boltzmann_density
    character(len=100) :: divertor_intersections
    character(len=100) :: tetr_moments
    character(len=100) :: exit_data
    character(len=100) :: grid_data
    character(len=100) :: electric_field
    character(len=100) :: density(2)   ! (species) — per-species RW density output
    character(len=100) :: pushing_problems
    end type filenames_t

    type(filenames_t) :: filenames

    type exit_data_t
    integer, dimension(:,:), allocatable :: lost
    real(dp), dimension(:,:), allocatable :: t_confined
    real(dp), dimension(:,:,:), allocatable :: x
    real(dp), dimension(:,:), allocatable :: vpar
    real(dp), dimension(:,:), allocatable :: vperp
    integer, dimension(:,:), allocatable :: integration_step
    integer, dimension(:,:), allocatable :: phi_0_mappings
    real(dp), dimension(:,:), allocatable :: flux_surface
    end type exit_data_t

    type(exit_data_t) :: exit_data

    type grid_t
    real(dp) :: amin
    real(dp) :: amax
    real(dp) :: cmin
    real(dp) :: cmax
    real(dp) :: raxis
    real(dp) :: zaxis
    real(dp) :: dist_from_o_point_within_grid !minimum radius of circle centered at magnetic axis completely contained in the grid
    real(dp) :: total_volume
    integer  :: ind_a
    integer  :: ind_b
    integer  :: ind_c
    integer, dimension(:,:), allocatable :: vertices_per_flux_surface !used in self_consistent_electric_field_mod
    integer, dimension(:,:), allocatable :: prisms_per_flux_tube !used in self_consistent_electric_field_mod
    integer, dimension(:), allocatable :: shell_of_prism   ! (n_prisms) flux shell each prism lies in
    real(dp), dimension(:), allocatable :: s_vertices     ! (grid_size(1)+1) s-coordinate of each flux surface
    real(dp), dimension(:), allocatable :: s_shell_volumes ! (grid_size(1))   volume of each flux shell
    integer,  dimension(:), allocatable :: hexa_to_vert   ! (n_hexahedra) vertex the hexahedron's charge is assigned to in 3D updates (0 = none)
    real(dp), dimension(:), allocatable :: vol_vert       ! (nvert) summed volume of the hexahedra assigned to each vertex (0 = not considered)
    end type grid_t

    type(grid_t) :: g

    type electric_potential_t
    real(dp), dimension(:), allocatable :: rho_flux_layer
    real(dp), dimension(:), allocatable :: rho_vert
    real(dp), dimension(:), allocatable :: phi_elec_from_rho
    real(dp), dimension(:), allocatable :: average_abs_phi_elec_from_rho
    real(dp), dimension(:), allocatable :: total_tracing_time
    real(dp) :: exit_time_correction = 1.0_dp
    real(dp) :: mean_abs_rho_at_first_update
    real(dp) :: mean_exit_time(2) = 0.0_dp  ! per species, set by RW routine and driver after honest push
    real(dp), dimension(:), allocatable :: relaxation_factor_shell ! (grid_size(1)) adaptive relaxation factor per flux shell
    real(dp), dimension(:), allocatable :: imbalance_prev          ! (grid_size(1)) relative charge imbalance of the previous update
    real(dp), dimension(:), allocatable :: imbalance_noise_prev    ! (grid_size(1)) its Monte Carlo noise level
    logical :: boole_have_imbalance_prev = .false.
    end type electric_potential_t

    type(electric_potential_t) :: ep

    type delta_s_delta_s_squared_t
    real(dp), dimension(:), allocatable    :: delta_s
    real(dp), dimension(:), allocatable    :: delta_s_squared
    logical, dimension(:), allocatable     :: boole_large_distance
    logical, dimension(:), allocatable     :: boole_hit_axis   ! calibration test particle was mirrored at the inner boundary (axis)
    real(dp), dimension(:), allocatable    :: time
    real(dp), dimension(:,:), allocatable  :: f_v
    integer                                :: k, j
    real(dp)                               :: s0
    integer, dimension(:), allocatable     :: check
    integer                                :: n_particles
    real(dp)                               :: temperature
    real(dp)                               :: integral_for_weight_normalisation
    end type delta_s_delta_s_squared_t

    type(delta_s_delta_s_squared_t) :: s

    type diffusion_coefficients
    real(dp), dimension(:,:), allocatable :: V                ! (grid_size+1, species)
    real(dp), dimension(:,:), allocatable :: V_from_first_run ! (grid_size+1, species)
    real(dp), dimension(:,:), allocatable :: D                ! (grid_size+1, species)
    real(dp), dimension(:,:), allocatable :: grad_V           ! (grid_size,   species)
    real(dp), dimension(:,:), allocatable :: grad_D           ! (grid_size,   species)
    real(dp), dimension(4,2)              :: polynomial_coefficients_for_D
    real(dp), dimension(3,2)              :: polynomial_coefficients_for_V
    logical,  dimension(2)                :: boole_cached_data_loaded = .false. ! (species) V_and_D_species<k>.dat read in
    real(dp), dimension(:,:), allocatable :: c_thermo         ! (grid_size+1, species) thermodiffusion c at the vertices (table)
    real(dp), dimension(:),   allocatable :: tab_s            ! thermodiffusion table: s of the rows
    real(dp), dimension(:,:), allocatable :: tab_E, tab_c     ! (n_E, n_s): -dPhi/ds [statV] (ascending) and c
    logical                               :: boole_thermo_table = .false.
    real(dp), dimension(:,:), allocatable :: E_cal, dD_meas, r_rest, qE_T ! (grid_size+1, species): calibration field -dPhi/ds, D' of the table, (V-D')/D - qE_cal/T, current qE/T
    real(dp), dimension(:,:), allocatable :: frac_axis, frac_edge ! (grid_size+1, species): fraction of calibration test particles mirrored at the axis / lost at the edge (1 = not calibrated)
    end type diffusion_coefficients

    type(diffusion_coefficients) dc

    type desired_density_t
    real(dp), dimension(:), allocatable :: value ! (grid_size(1)+1) target electron/ion density at each s-vertex
    real(dp), dimension(:), allocatable :: grad  ! (grid_size(1))   piecewise-constant d(value)/ds per flux shell
    end type desired_density_t

    type(desired_density_t) :: desired_density

    type particle_source_t
    real(dp), dimension(:), allocatable :: value ! (grid_size(1)+1) particle source amplitude per s-vertex
    real(dp), dimension(:), allocatable :: grad  ! (grid_size(1))   piecewise-constant d(value)/ds per flux shell
    end type particle_source_t

    type(particle_source_t) :: particle_source

    type one_d_t
    real(dp), dimension(:,:), allocatable :: densities
    logical                               :: boole_print_densities
    real(dp), dimension(:,:), allocatable :: marker_sum     ! (grid_size(1), species) sum over markers of each marker's density contribution to the shell
    real(dp), dimension(:,:), allocatable :: marker_sum_sq  ! (grid_size(1), species) sum over markers of its square
    real(dp), dimension(:,:), allocatable :: sigma          ! (grid_size(1), species) statistical error of densities
    real(dp), dimension(:,:,:), allocatable :: response     ! (shell, birth shell, species) sum of the markers' density contributions by birth shell (boole_write_response_matrix)
    real(dp) :: mismatch = 0.0_dp, mismatch_noise = 0.0_dp                ! quasineutrality mismatch and its noise level
    real(dp) :: source_residual = 0.0_dp, source_residual_noise = 0.0_dp  ! |n - n_target| residual and its noise level
    end type one_d_t

    type(one_d_t) one_d

    type particle_status_t
    logical :: initialized
    logical :: lost
    logical :: exit !used in divertor heat loads mod
    end type particle_status_t

    type time_t
    real(dp) :: step
    real(dp) :: remain
    real(dp) :: confined
    real(dp) :: step_anomalous_transport
    end type time_t

    type weights_t
    complex(dp), dimension(:,:), allocatable :: w         ! current weight (complex for delta-f, Im=0 in other applets)
    complex(dp), dimension(:,:), allocatable :: original  ! original weight, used in helical_core for delta-f damping
    end type weights_t

    type(weights_t) :: weights

    real(dp) :: maximum_s

end module gorilla_applets_types_mod