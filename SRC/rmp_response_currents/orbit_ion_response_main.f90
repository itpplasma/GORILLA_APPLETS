module orbit_ion_response_driver_mod
    ! Large-aspect-ratio ion response on actual equilibrium tetrahedral paths.
    ! Energy is closed at each GLOBAL magnetic moment before mu integration.
    use, intrinsic :: iso_fortran_env, only: dp=>real64,int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use omp_lib, only: omp_get_wtime,omp_get_max_threads
    use cylindrical_ion_mu_response_mod, only: ion_mu_source,ion_mu_deposit,assemble_cylindrical_ion_mu, &
        assemble_diffused_ion_mu,ion_mu_geometry,ion_mu_source_geometry
    use cylindrical_ion_response_mod, only: perpendicular_rule
    use cylindrical_electron_response_mod, only: close_energy_response
    use orbit_timestep_gorilla_mod, only: initialize_gorilla,orbit_timestep_gorilla
    use gorilla_settings_mod, only: load_gorilla_inp,ipusher,coord_system, &
        boole_helical_pert,boole_pert_from_mephit,boole_axi_noise_vector_pot, &
        boole_axi_noise_elec_pot,boole_non_axi_noise_vector_pot,boole_strong_electric_field,boole_magnetic_drift
    use tetra_grid_settings_mod, only: load_tetra_grid_inp,R0_analytic_circ,n_field_periods_manual,grid_kind, &
        a_analytic_circ,sfc_s_min,sfc_s_max,n3
    use tetra_physics_mod, only: tetra_physics,particle_mass,particle_charge, pind, tetra_x1
    use tetra_grid_mod, only: tetra_grid,verts_sthetaphi,verts_rphiz
    use magdata_in_symfluxcoor_mod, only: raxis,zaxis,psipol_max,psitor_max
    use magdata_in_symfluxcoordinates_mod, only: magdata_in_symfluxcoord_ext
    use ion_reentry_rules_mod, only: reentry_exit_accepted
    use supporting_functions_mod, only: bmod_func,energy_tot_func
    use field_analytic_circ_mod, only: psi_pol_analytic_circ
    use collis_ions, only: exact_ou_velocity,getran,collis_init,coleff,stost
    use constants, only: echarge,ev2erg
    use pusher_tetra_func_mod, only: pusher_handover2neighbour
    use find_tetra_mod, only: find_tetra_hint
    use anomalous_transport_displacement_mod, only: anomalous_transport_displacement,compute_diffusion_cholesky
    implicit none
    private
    public :: run_orbit_ion_response
    real(dp),parameter :: pi=acos(-1.0_dp)
    complex(dp),parameter :: ii=(0.0_dp,1.0_dp)
    character(1024) :: input_path,output_path,tag,arg
    integer :: M,N,model,mmode,nmode,species,unit,j,k,d,imu,ir,im,ib,col,refinement=1
    integer :: radial_samples=16,markers=32,batches=4,n_mu=8,seed=18371
    real(dp) :: L,rm,clight,lag_nu=8,nu_dt=.05_dp,phase_step=.15_dp,mu_reference_scale=1,prefix_lag_nu=0
    ! Uniform shift of all injection radii [cm]; zero keeps the legacy sample positions.
    real(dp) :: radial_sample_shift_cm=0
    logical :: cylinder_only=.false.
    ! Constant perpendicular anomalous diffusion [cm^2/s] of the guiding centre,
    ! split into kicks of nominal RMS length diffusion_step_cm. Zero is legacy.
    real(dp) :: anomalous_diffusion_coefficient=0,diffusion_step_cm=.1_dp
    ! Cylinder-only check: deposit the diffused virtual path itself instead of
    ! the paired difference, to compare its raw channels with the reference.
    logical :: diffusion_reference_check=.false.
    ! Paired estimator: trace every marker with and without diffusion on shared
    ! Hamiltonian/collision draws (separate deterministic stream for the kicks),
    ! writing the D=0 partner to *_D0* files for paired differences.
    logical :: paired_diffusion=.false.
    ! Contiguous radial-sample subset for parallel processes; 0 means all.
    ! Raw per-mu corrections (ion_paired_mu.dat) of disjoint subsets add exactly.
    integer :: radial_sample_first=1,radial_sample_last=0
    ! Reseed the intrinsic stream per (mu node, radial sample) so that disjoint
    ! subsets reproduce a full run; required for subsets, default legacy stream.
    logical :: sample_streams=.false.
    ! Write the raw per-mu channels as unformatted stream (ion_paired_mu.bin)
    ! instead of text; needed for large Fourier bases.
    logical :: raw_binary=.false.
    integer :: raw_unit
    integer :: diffusion_relocations=0
    ! Diagnostic trace of one marker (mu node, radial sample, marker): every
    ! kick and pusher step with signed face distances; 0 disables. Output only.
    integer :: debug_marker(3)=0,debug_unit=0
    ! Opt-in periodic radial re-entry (period L) at the radial mesh boundary.
    logical :: radial_reentry=.false.
    real(dp) :: reentry_vertex(2)=0,reentry_flux(2)=0
    real(dp) :: reentry_max_flux_error=0,reentry_max_angle_error=0,reentry_max_phase_error=0
    integer :: radial_reentries=0,reentry_histories=0,reentry_unit=0
    ! Opt-in edge loss: an ion that really leaves through a radial mesh boundary ends its
    ! actual path there (zero source afterwards); the virtual cylinder path continues.
    ! Writes one line per history to ion_edge_histories.dat. Default runs are unchanged.
    logical :: edge_loss=.false.
    integer :: edge_lost(2)=0,edge_unit=0
    ! Opt-in outer field: orbit corrections only for radial samples within outer_switch_cm of
    ! the window centre (the core); samples farther out keep the cylinder response (zero
    ! correction), i.e. KIM's periodized model. A core history uses, wherever it is farther
    ! than outer_switch_cm from the centre, the physical (non-periodized) background of
    ! outer_field_file and the outer potential phi_out(r) per unit Br in place of the window
    ! Fourier modes: Phi-column sources vanish there and the k=0 Br column receives the drive
    ! of phi_out. The GORILLA equilibrium must then be built from the physical background.
    character(1024) :: outer_field_file=''
    real(dp) :: outer_switch_cm=0
    logical :: outer_active=.false.
    integer :: outer_points=0,outer_histories=0,probe_sample=1,probes_lost=0
    real(dp),allocatable :: outer_bg(:,:)
    complex(dp),allocatable :: outer_phi(:)
    real(dp) :: outer_history_time=0,outer_outside_time=0
    ! EFIT equilibrium (grid_kind 2): flux table psi_pol -> KIM r_eff and s from ion_flux_table.dat,
    ! straight-field-line angle by Newton on the symmetry-flux-coordinate tables, and the mode
    ! numbers of the perturbation phase in GORILLA's (theta*, phi) (0: KIM's m, n).
    ! poloidal_sampling: 1 uniform geometric angle about the magnetic axis, 2 volume-weighted theta*.
    logical :: efit=.false.
    integer :: orbit_mmode=0,orbit_nmode=0,poloidal_sampling=1
    integer,parameter :: theta_table_points=2048
    real(dp) :: flux_s(8193)
    real(dp),allocatable :: theta_cdf(:)
    ! Last (s, theta*) of the marker being traced: Newton start for its next position. Reset per
    ! marker, so results do not depend on how markers are distributed over threads.
    real(dp) :: theta_cache(2)=0
    logical :: theta_cache_valid=.false.
    ! EFIT options. local_kperp: gyroaverages of the actual path use the local radial wavenumber
    ! k_r |grad r_eff| (the binormal part stays k_s; k_s rho << 1). sideband_max (output only):
    ! the actual-path response is also projected onto theta* harmonics m'=m+shift (GORILLA angle),
    ! |shift| <= sideband_max, with uniform-theta* weights (ion_sidebands.bin).
    logical :: local_kperp=.false.
    integer :: sideband_max=0
    ! |grad s| at this thread's last converged theta* inversion (newton_theta).
    real(dp) :: last_grad_s=0
    !$OMP THREADPRIVATE(theta_cdf,theta_cache,theta_cache_valid,last_grad_s)
    complex(dp),allocatable :: sidebands(:,:,:,:,:),sideband_mean(:,:,:,:),sideband_batches(:,:,:,:,:)
    ! Start-point |grad r_eff| range and largest relative difference to the mesh's |grad psi| dr/dpsi.
    real(dp) :: metric_range(2)=[huge(1.0_dp),-huge(1.0_dp)],metric_mesh_difference=0
    ! Opt-in: after its OU pass, each marker's actual path is replayed with GORILLA's test-particle
    ! Coulomb operator (stost mode 1: test ion on the ions and electrons of the background, physical
    ! rates, no field-particle term, so no momentum or energy conservation). The replay uses the OU
    ! pass's steps and normal draws (pitch <- OU draw, energy <- its Box-Muller partner); its other
    ! draws come from a per-marker counter-based stream, so the OU output is unchanged. mu changes
    ! on the Coulomb path: its source gyroaverage and perpendicular energy use the current mu, the
    ! observation at the start keeps the node's mu. The virtual cylinder is the same in both passes,
    ! so deposit(Coulomb path) - deposit(OU path) is the paired change; written per mu node to
    ! ion_full_delta_mu.bin (int32 node,d,batches; complex128 prefix(d,d,9,batches), total(...)).
    logical :: full_collisions=.false.
    ! Check of the replay machinery: replay with the OU kick and the node's mu (delta must vanish).
    logical :: full_replay_check=.false.
    real(dp),parameter :: full_pitch_step=.1_dp,full_max_step=30
    real(dp),allocatable :: electron_bg(:,:)
    complex(dp),allocatable :: full_delta(:,:,:,:),full_delta_prefix(:,:,:,:)
    integer :: full_unit
    integer(int64) :: full_kicks=0,full_substeps=0
    integer :: full_max_substeps=0,full_pitch_resets=0,full_pitch_reflections=0,full_speed_reflections=0
    integer :: full_lost=0
    real(dp) :: full_rate_ratio(2)=[huge(1.0_dp),-huge(1.0_dp)]
    ! Per mu node: Maxwellian-weighted (measure at the start point) sums of (E_end - E_start)/(3T/2)
    ! over the Coulomb paths that stayed in the mesh, and of the weights; the node-weighted mean
    ! vanishes for a Maxwellian start, up to the mu quadrature and the bias of losing paths.
    real(dp),allocatable :: full_node_energy(:),full_node_weight(:)
    ! The same for the OU paths (OU at KIM's nu also keeps a Maxwellian): separates loss bias from drift.
    real(dp),allocatable :: ou_node_energy(:),ou_node_weight(:)
    namelist /ion_orbit_response/ radial_samples,markers,batches,n_mu,seed,lag_nu,nu_dt,phase_step, &
        mu_reference_scale,cylinder_only,prefix_lag_nu,radial_sample_shift_cm, &
        anomalous_diffusion_coefficient,diffusion_step_cm,diffusion_reference_check,paired_diffusion, &
        radial_sample_first,radial_sample_last,sample_streams,raw_binary,debug_marker,radial_reentry, &
        edge_loss,outer_field_file,outer_switch_cm,orbit_mmode,orbit_nmode,poloidal_sampling,local_kperp,sideband_max, &
        full_collisions,full_replay_check
    complex(dp),allocatable :: exact0(:,:,:),bare0(:,:,:),cylinder_closed0(:,:,:)
    complex(dp),allocatable :: corrections0(:,:,:,:),mean0(:,:,:),batches0(:,:,:,:),integrated_exact0(:,:,:)
    complex(dp),allocatable :: prefix_corrections0(:,:,:,:),prefix_mean0(:,:,:),prefix_batches0(:,:,:,:)
    complex(dp),allocatable :: sample0(:,:,:),prefix_sample0(:,:,:)
    integer :: closure_unit0,prefix_closure_unit0,paired_unit0
    real(dp) :: diffusion_bounds(2)=0
    integer :: diffusion_kicks=0,diffusion_reflections=0
    real(dp),allocatable :: bg(:,:),wave(:),nodes(:),weights(:)
    integer,allocatable :: seed_array(:)
    real(dp) :: bg0(14),reference_bg(14),mu_ref,lambda,r0,closure_error,rcond,mesh_seconds,start_time
    ! Radial samples are traced in parallel (trace_sample); each thread keeps its own sample state
    ! and buffers its per-history output lines, written in sample order.
    character(len=:),allocatable :: edge_lines,reentry_lines
    !$OMP THREADPRIVATE(r0,bg0,edge_lines,reentry_lines)
    real(dp) :: max_energy_error=0,max_reversal_error=0,max_mu_error=0,max_excursion=0,max_phase_difference=0
    ! Check of the phase orientation (EFIT and circle): E x B phase rate of a resting ion over KIM's omega_E.
    real(dp) :: exb_ratio_range(2)=[huge(1.0_dp),-huge(1.0_dp)]
    real(dp) :: mass_from_background,charge_from_background
    complex(dp),allocatable :: exact(:,:,:),bare(:,:,:),cylinder_closed(:,:,:),closed(:,:,:)
    complex(dp),allocatable :: corrections(:,:,:,:),mean_result(:,:,:),batch_results(:,:,:,:)
    complex(dp),allocatable :: integrated_exact(:,:,:)
    complex(dp),allocatable :: projection(:),sample_result(:,:,:)
    integer,parameter :: flux_points=8193
    real(dp) :: flux_r(flux_points),flux_psi(flux_points)
    complex(dp),allocatable :: prefix_corrections(:,:,:,:),prefix_mean(:,:,:),prefix_batches(:,:,:,:)
    complex(dp),allocatable :: prefix_sample(:,:,:)
    integer :: progress,diagnostics,closure_unit,prefix_closure_unit,paired_unit,prefix_checkpoint_count=0
contains
    subroutine run_orbit_ion_response()
        integer :: isample
        logical :: threaded
        complex(dp),allocatable :: acc(:,:,:,:),acc_prefix(:,:,:,:),acc0(:,:,:,:),acc_prefix0(:,:,:,:)
        complex(dp),allocatable :: sacc(:,:,:,:,:),accf(:,:,:,:),accf_prefix(:,:,:,:)
    call get_command_argument(1,input_path)
    call get_command_argument(2,output_path)
    call get_command_argument(3,arg)
    if(len_trim(input_path)==0.or.len_trim(output_path)==0) &
        error stop 'usage: gorilla_orbit_ion_response.x background response [refinement]'
    if(len_trim(arg)>0) read(arg,*) refinement
    open(newunit=unit,file=trim(input_path),status='old')
    read(unit,'(a)') tag
    if(trim(tag)/='GK_ION_BACKGROUND_V1') error stop 'wrong ion background format'
    read(unit,*) M,N,model,mmode,nmode,species
    read(unit,*) L,rm,clight
    if(M<0.or.N<2*M+1.or.L<=0.or.clight<=0.or.species<1.or.refinement<1) &
        error stop 'invalid ion orbit metadata'
    if(model/=0.and.model/=1) error stop 'ion orbit provider supports OU models 0/1'
    allocate(bg(N,14));do j=1,N;read(unit,*) bg(j,:);end do;close(unit)
    if(.not.all(ieee_is_finite(bg))) error stop 'nonfinite ion background'
    if(any(bg(:,5:7)<=0).or.any(bg(:,8)==0).or.any(bg(:,13)<=0).or.any(bg(:,14)<0)) &
        error stop 'invalid ion thermal parameters'
    open(newunit=unit,file='ion_orbit_response.nml',status='old')
    read(unit,nml=ion_orbit_response);close(unit)
    if(radial_samples<2*M+1.or.markers<1.or.batches<2.or.mod(markers,batches)/=0.or.n_mu<2) &
        error stop 'invalid ion orbit quadrature/batches'
    if(.not.all(ieee_is_finite([lag_nu,nu_dt,phase_step,mu_reference_scale,prefix_lag_nu,radial_sample_shift_cm]))) &
        error stop 'nonfinite ion orbit settings'
    if(2*abs(radial_sample_shift_cm)*radial_samples>=L) &
        error stop 'radial_sample_shift_cm must stay inside half a sample spacing'
    if(.not.ieee_is_finite(anomalous_diffusion_coefficient).or.anomalous_diffusion_coefficient<0) &
        error stop 'invalid anomalous diffusion coefficient'
    if(anomalous_diffusion_coefficient>0.and.(.not.ieee_is_finite(diffusion_step_cm).or.diffusion_step_cm<=0)) &
        error stop 'invalid diffusion substep length'
    if(diffusion_reference_check.and.(.not.cylinder_only.or.prefix_lag_nu<=0)) &
        error stop 'diffusion reference check requires cylinder_only and a prefix window'
    if(paired_diffusion.and.(anomalous_diffusion_coefficient<=0.or.diffusion_reference_check.or.prefix_lag_nu<=0)) &
        error stop 'paired diffusion requires D>0, a prefix window and no reference check'
    if(radial_reentry.and.(cylinder_only.or.anomalous_diffusion_coefficient>0.or.paired_diffusion)) &
        error stop 'radial re-entry requires actual orbits without anomalous diffusion'
    if(edge_loss.and.(cylinder_only.or.anomalous_diffusion_coefficient>0.or.paired_diffusion.or.radial_reentry)) &
        error stop 'edge loss requires actual orbits without anomalous diffusion or re-entry'
    if(len_trim(outer_field_file)>0) then
        if(cylinder_only.or.anomalous_diffusion_coefficient>0.or.paired_diffusion.or.radial_reentry) &
            error stop 'outer field requires actual orbits without anomalous diffusion or re-entry'
        if(.not.(outer_switch_cm>0.and.outer_switch_cm<L/2)) error stop 'outer_switch_cm must lie in (0,L/2)'
        if(.not.sample_streams) error stop 'outer field requires sample_streams (skipped samples keep other streams)'
        call read_outer_field()
        outer_active=.true.
        ! The conservation/reversal probe runs on the first core sample instead of sample 1.
        probe_sample=0
        do j=radial_samples,1,-1
            if(abs(bg(1,1)+(j-.5_dp)*L/radial_samples+radial_sample_shift_cm-rm)<=outer_switch_cm) probe_sample=j
        end do
        if(probe_sample==0) error stop 'outer field: no radial sample inside outer_switch_cm'
    else if(outer_switch_cm/=0) then
        error stop 'outer_switch_cm requires outer_field_file'
    end if
    if(radial_sample_last==0) radial_sample_last=radial_samples
    if(radial_sample_first<1.or.radial_sample_last>radial_samples.or.radial_sample_first>radial_sample_last) &
        error stop 'invalid radial sample subset'
    if((radial_sample_first/=1.or.radial_sample_last/=radial_samples).and.(prefix_lag_nu<=0.or..not.sample_streams)) &
        error stop 'radial subsets require a prefix window (raw per-mu channels) and sample_streams'
    if(min(lag_nu,nu_dt,phase_step,mu_reference_scale)<=0) error stop 'invalid ion orbit step/lag'
    if(prefix_lag_nu<0.or.prefix_lag_nu>lag_nu) error stop 'prefix must be zero or within total lag'
    call sample_background(rm,reference_bg)
    mu_ref=mu_reference_scale*reference_bg(7)**2/reference_bg(13)
    call perpendicular_rule(n_mu,nodes,weights)
    call random_seed(size=j);allocate(seed_array(j));seed_array=seed
    call random_seed(put=seed_array)
    mesh_seconds=0
    if(.not.cylinder_only) then
        call load_gorilla_inp();call load_tetra_grid_inp()
        if((grid_kind/=5.and.grid_kind/=2).or.coord_system/=1.or.ipusher/=2) &
            error stop 'ion benchmark requires analytic-circular or EFIT cylindrical-coordinate polynomial pusher'
        efit=grid_kind==2
        if(efit.and.(anomalous_diffusion_coefficient>0.or.paired_diffusion.or.radial_reentry.or. &
            radial_sample_shift_cm/=0)) error stop 'EFIT geometry: no diffusion, re-entry or radial shift'
        if(poloidal_sampling/=1.and.(.not.efit.or.poloidal_sampling/=2)) error stop 'invalid poloidal_sampling'
        if(boole_helical_pert.or.boole_pert_from_mephit.or.boole_axi_noise_vector_pot.or. &
            boole_axi_noise_elec_pot.or.boole_non_axi_noise_vector_pot) &
            error stop 'linear ion response requires an unperturbed equilibrium orbit field'
        if(.not.boole_strong_electric_field) error stop 'ion benchmark requires the matched equilibrium Er'
        start_time=omp_get_wtime()
        call initialize_gorilla(ipert_in=0)
        mesh_seconds=omp_get_wtime()-start_time
        do j=1,N
            mass_from_background=bg(j,12)*1.6022e-12_dp/bg(j,7)**2
            charge_from_background=bg(j,8)*mass_from_background*clight/bg(j,13)
            ! Arithmetic consistency of the actual exported mass/charge, not a physics tolerance.
            if(abs(mass_from_background/particle_mass-1)>256*epsilon(1.0_dp).or. &
                abs(charge_from_background/particle_charge-1)>256*epsilon(1.0_dp)) &
                error stop 'GORILLA pusher species differs from exported ion species'
        end do
        if(efit) then
            call read_flux_table()
        else
            do j=1,flux_points
                flux_r(j)=1+(a_analytic_circ-1)*real(j-1,dp)/(flux_points-1)
                flux_psi(j)=abs(psi_pol_analytic_circ(flux_r(j)))
            end do
        end if
        if(orbit_mmode==0.and.orbit_nmode==0) then
            orbit_mmode=mmode;orbit_nmode=nmode
        end if
        if(anomalous_diffusion_coefficient>0) then
            ! Reflect inside the mesh-contained annulus (same construction as the
            ! electron provider): inner vertex circle and outer polygon apothem.
            diffusion_bounds=sqrt([sfc_s_min,sfc_s_max]*(R0_analytic_circ-sqrt(R0_analytic_circ**2 &
                -a_analytic_circ**2))*(2*R0_analytic_circ-[sfc_s_min,sfc_s_max]*(R0_analytic_circ &
                -sqrt(R0_analytic_circ**2-a_analytic_circ**2))))
            diffusion_bounds(2)=diffusion_bounds(2)*cos(pi/n3)
            if(diffusion_bounds(1)>=diffusion_bounds(2)) error stop 'mesh-contained reflecting annulus is empty'
        end if
        if(edge_loss) then
            ! Radial boundary vertex circles, used to tell the inner from the outer exit.
            if(efit) then
                ! EFIT: flux radii of the boundary surfaces; the exit side compares flux radii.
                reentry_vertex=[r_of_s(sfc_s_min),r_of_s(sfc_s_max)]
            else
                reentry_vertex=sqrt([sfc_s_min,sfc_s_max]*(R0_analytic_circ-sqrt(R0_analytic_circ**2 &
                    -a_analytic_circ**2))*(2*R0_analytic_circ-[sfc_s_min,sfc_s_max]*(R0_analytic_circ &
                    -sqrt(R0_analytic_circ**2-a_analytic_circ**2))))
            end if
            open(newunit=edge_unit,file='ion_edge_histories.dat',status='new')
            write(edge_unit,'(a)') '# mu_node radial_sample marker r0_cm lambda u0_over_vT theta0 '// &
                'dr_at_lag/8 dr_at_lag/4 dr_at_lag/2 dr_at_lag r_min r_max loss_time_nu(-1:none) loss_side(1 inner,2 outer)'
        end if
        if(radial_reentry) then
            ! Radial boundary vertex circles; their flux labels use the same table as flux_radius.
            reentry_vertex=sqrt([sfc_s_min,sfc_s_max]*(R0_analytic_circ-sqrt(R0_analytic_circ**2 &
                -a_analytic_circ**2))*(2*R0_analytic_circ-[sfc_s_min,sfc_s_max]*(R0_analytic_circ &
                -sqrt(R0_analytic_circ**2-a_analytic_circ**2))))
            do j=1,2
                reentry_flux(j)=flux_label(abs(psi_pol_analytic_circ(reentry_vertex(j))))
            end do
            if(reentry_flux(2)-reentry_flux(1)<=L) &
                error stop 'radial re-entry needs a mesh annulus wider than the window period'
            open(newunit=reentry_unit,file='ion_reentry_histories.dat',status='new')
            write(reentry_unit,'(a)') '# mu_node radial_sample marker r0_cm unwrapped_net_displacement_cm '// &
                'lambda u0_over_vT reentries'
        end if
    end if
    if((local_kperp.or.sideband_max/=0).and..not.efit) error stop 'local_kperp and sidebands need the EFIT geometry'
    if(sideband_max<0) error stop 'invalid sideband_max'
    if(full_collisions) then
        if(cylinder_only.or.anomalous_diffusion_coefficient>0.or.paired_diffusion.or.radial_reentry) &
            error stop 'full_collisions: actual orbits without diffusion, pairing or re-entry'
        call read_electron_background()
        allocate(full_node_energy(n_mu),full_node_weight(n_mu));full_node_energy=0;full_node_weight=0
        allocate(ou_node_energy(n_mu),ou_node_weight(n_mu));ou_node_energy=0;ou_node_weight=0
    end if
    if(full_replay_check.and..not.full_collisions) error stop 'full_replay_check needs full_collisions'
    d=2*M+1
    if(sideband_max>0) then
        allocate(sidebands(d,d,4,batches,-sideband_max:sideband_max),sideband_mean(d,d,4,-sideband_max:sideband_max), &
            sideband_batches(d,d,4,batches,-sideband_max:sideband_max))
        sideband_mean=0;sideband_batches=0
    end if
    allocate(wave(d),corrections(d,d,9,batches),mean_result(d,d,4),batch_results(d,d,4,batches))
    allocate(projection(d),sample_result(d,d,9),integrated_exact(d,d,4))
    if(full_collisions) then
        allocate(full_delta(d,d,9,batches),full_delta_prefix(d,d,9,batches))
        open(newunit=full_unit,file='ion_full_delta_mu.bin',status='new',access='stream',form='unformatted')
    end if
    wave=2*pi*real([(j-M-1,j=1,d)],dp)/L
    mean_result=0;batch_results=0;integrated_exact=0
    allocate(prefix_sample(d,d,9))
    if(prefix_lag_nu>0) then
        allocate(prefix_corrections(d,d,9,batches),prefix_mean(d,d,4),prefix_batches(d,d,4,batches))
        prefix_mean=0;prefix_batches=0
        open(newunit=prefix_closure_unit,file='ion_prefix_mu_closure.dat',status='new')
        write(prefix_closure_unit,'(a)') '# node lambda weight mean_closure_residual mean_rcond'
        if(raw_binary) then
            ! Layout per mu node: int32 node,d,batches; complex128 bare(d,d,9),
            ! exact(d,d,4), prefix(d,d,9,batches), total(d,d,9,batches).
            open(newunit=raw_unit,file='ion_paired_mu.bin',status='new',access='stream',form='unformatted')
        else
            open(newunit=paired_unit,file='ion_paired_mu.dat',status='new')
            write(paired_unit,'(a)') '# node batch window channel column row real imag'
            write(paired_unit,'(a)') '# window 0=bare, 1=prefix correction, 2=total correction, 3=exact closed'
        end if
    end if
    if(paired_diffusion) then
        allocate(corrections0(d,d,9,batches),mean0(d,d,4),batches0(d,d,4,batches),integrated_exact0(d,d,4))
        allocate(prefix_corrections0(d,d,9,batches),prefix_mean0(d,d,4),prefix_batches0(d,d,4,batches))
        allocate(sample0(d,d,9),prefix_sample0(d,d,9))
        mean0=0;batches0=0;integrated_exact0=0;prefix_mean0=0;prefix_batches0=0
        open(newunit=closure_unit0,file='ion_mu_closure_D0.dat',status='new')
        write(closure_unit0,'(a)') '# node lambda weight mean_closure_residual mean_rcond'
        open(newunit=prefix_closure_unit0,file='ion_prefix_mu_closure_D0.dat',status='new')
        write(prefix_closure_unit0,'(a)') '# node lambda weight mean_closure_residual mean_rcond'
        open(newunit=paired_unit0,file='ion_paired_mu_D0.dat',status='new')
        write(paired_unit0,'(a)') '# node batch window channel column row real imag (D=0 partner)'
    end if
    open(newunit=progress,file='ion_orbit_progress.dat',status='new')
    write(progress,'(a)') '# mu_node radial_sample elapsed_seconds'
    open(newunit=closure_unit,file='ion_mu_closure.dat',status='new')
    write(closure_unit,'(a)') '# node lambda weight mean_closure_residual mean_rcond'
    start_time=omp_get_wtime()
    ! Threads only with per-sample random streams and without diffusion (shared kick state).
    threaded=sample_streams.and.anomalous_diffusion_coefficient<=0.and..not.paired_diffusion
    if(omp_get_max_threads()>1.and..not.threaded) print '(a)', &
        'orbit ion response: radial samples traced serially (needs sample_streams, no diffusion)'
    do imu=1,n_mu
        lambda=nodes(imu)
        call assemble_cylindrical_ion_mu(bg,M,L,clight,lambda,mu_ref,model,exact,bare,refinement)
        if(anomalous_diffusion_coefficient>0) then
            ! Diffused reference with the same structure as D=0: locally restored
            ! exact part and bare channels for the paired field-space closure.
            if(paired_diffusion) then
                call move_alloc(exact,exact0);call move_alloc(bare,bare0)
                integrated_exact0=integrated_exact0+weights(imu)*exact0
                if(model==1) call close_energy_response(bare0,cylinder_closed0,closure_error,rcond)
                corrections0=0;prefix_corrections0=0
            end if
            if(allocated(exact)) deallocate(exact,bare)
            call assemble_diffused_ion_mu(bg,M,L,clight,lambda,mu_ref,model,anomalous_diffusion_coefficient,exact,bare)
        end if
        integrated_exact=integrated_exact+weights(imu)*exact
        if(model==1) call close_energy_response(bare,cylinder_closed,closure_error,rcond)
        corrections=0
        if(prefix_lag_nu>0) prefix_corrections=0
        if(sideband_max>0) sidebands=0
        if(full_collisions) then
            full_delta=0;full_delta_prefix=0
        end if
        ! Samples in parallel (sample streams, no diffusion); sums and output in sample order,
        ! so results do not depend on the number of threads.
        !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(isample,acc,acc_prefix,acc0,acc_prefix0,sacc,accf,accf_prefix) IF(threaded)
        allocate(acc(d,d,9,batches),acc_prefix(d,d,9,batches))
        if(full_collisions) then
            allocate(accf(d,d,9,batches),accf_prefix(d,d,9,batches))
        else
            allocate(accf(0,0,0,0),accf_prefix(0,0,0,0))
        end if
        if(sideband_max>0) then
            allocate(sacc(d,d,4,batches,-sideband_max:sideband_max))
        else
            allocate(sacc(0,0,0,0,0))
        end if
        if(paired_diffusion) then
            allocate(acc0(d,d,9,batches),acc_prefix0(d,d,9,batches))
        else
            allocate(acc0(0,0,0,0),acc_prefix0(0,0,0,0))
        end if
        edge_lines='';reentry_lines=''
        !$OMP DO ORDERED SCHEDULE(DYNAMIC,1)
        do isample=radial_sample_first,radial_sample_last
            call trace_sample(isample,acc,acc_prefix,acc0,acc_prefix0,sacc,accf,accf_prefix)
            !$OMP ORDERED
            corrections=corrections+acc
            if(full_collisions) then
                full_delta=full_delta+accf;full_delta_prefix=full_delta_prefix+accf_prefix
            end if
            if(sideband_max>0) sidebands=sidebands+sacc
            if(prefix_lag_nu>0) prefix_corrections=prefix_corrections+acc_prefix
            if(paired_diffusion) then
                corrections0=corrections0+acc0
                prefix_corrections0=prefix_corrections0+acc_prefix0
            end if
            if(len(edge_lines)>0) write(edge_unit,'(a)') edge_lines(1:len(edge_lines)-1)
            if(len(reentry_lines)>0) write(reentry_unit,'(a)') reentry_lines(1:len(reentry_lines)-1)
            edge_lines='';reentry_lines=''
            write(progress,'(2i8,es24.16)') imu,isample,omp_get_wtime()-start_time
            flush(progress)
            !$OMP END ORDERED
        end do
        !$OMP END DO
        deallocate(acc,acc_prefix,acc0,acc_prefix0,sacc,accf,accf_prefix)
        !$OMP END PARALLEL
        if(full_collisions) then
            write(full_unit) int(imu,4),int(d,4),int(batches,4),full_delta_prefix,full_delta
            flush(full_unit)
        end if
        closure_error=0;rcond=1
        if(model==1) then
            call close_energy_response(bare+sum(corrections,dim=4)/batches,closed,closure_error,rcond)
            mean_result=mean_result+weights(imu)*(exact+closed-cylinder_closed)
            deallocate(closed)
        else
            mean_result=mean_result+weights(imu)*(exact+sum(corrections(:,:,1:4,:),dim=4)/batches)
        end if
        write(closure_unit,'(i8,4es24.16)') imu,lambda,weights(imu),closure_error,rcond
        flush(closure_unit)
        do ib=1,batches
            if(model==1) then
                call close_energy_response(bare+corrections(:,:,:,ib),closed,closure_error,rcond)
                batch_results(:,:,:,ib)=batch_results(:,:,:,ib)+weights(imu)*(exact+closed-cylinder_closed)
                deallocate(closed)
            else
                batch_results(:,:,:,ib)=batch_results(:,:,:,ib)+weights(imu)*(exact+corrections(:,:,1:4,ib))
            end if
        end do
        if(sideband_max>0) then
            ! Unclosed channels 1:4; the cylinder (exact) part has no sidebands.
            sideband_mean=sideband_mean+weights(imu)*sum(sidebands,dim=4)/batches
            sideband_batches=sideband_batches+weights(imu)*sidebands
            sideband_mean(:,:,:,0)=sideband_mean(:,:,:,0)+weights(imu)*exact
            do ib=1,batches
                sideband_batches(:,:,:,ib,0)=sideband_batches(:,:,:,ib,0)+weights(imu)*exact
            end do
        end if
        if(prefix_lag_nu>0) then
            closure_error=0;rcond=1
            if(model==1) then
                call close_energy_response(bare+sum(prefix_corrections,dim=4)/batches,closed,closure_error,rcond)
                prefix_mean=prefix_mean+weights(imu)*(exact+closed-cylinder_closed)
                deallocate(closed)
            else
                prefix_mean=prefix_mean+weights(imu)*(exact+sum(prefix_corrections(:,:,1:4,:),dim=4)/batches)
            end if
            write(prefix_closure_unit,'(i8,4es24.16)') imu,lambda,weights(imu),closure_error,rcond
            flush(prefix_closure_unit)
            if(raw_binary) then
                write(raw_unit) int(imu,4),int(d,4),int(batches,4),bare,exact,prefix_corrections,corrections
                flush(raw_unit)
            else
                call write_mu_channels(0,0,bare)
                call write_mu_channels(0,3,exact)
            end if
            do ib=1,batches
                if(.not.raw_binary) then
                    call write_mu_channels(ib,1,prefix_corrections(:,:,:,ib))
                    call write_mu_channels(ib,2,corrections(:,:,:,ib))
                end if
                if(model==1) then
                    call close_energy_response(bare+prefix_corrections(:,:,:,ib),closed,closure_error,rcond)
                    prefix_batches(:,:,:,ib)=prefix_batches(:,:,:,ib)+weights(imu)*(exact+closed-cylinder_closed)
                    deallocate(closed)
                else
                    prefix_batches(:,:,:,ib)=prefix_batches(:,:,:,ib)+weights(imu)*(exact+prefix_corrections(:,:,1:4,ib))
                end if
            end do
            if(.not.raw_binary) flush(paired_unit)
        end if
        if(paired_diffusion) call close_paired_partner()
        deallocate(exact,bare)
        if(allocated(cylinder_closed)) deallocate(cylinder_closed)
        print *, 'Completed ion magnetic-moment node ',imu,'/',n_mu
        flush(6)
    end do
    close(progress);close(closure_unit)
    if(full_collisions) close(full_unit)
    call write_response(trim(output_path),mean_result)
    call write_response('ion_orbit_cylinder_reference.dat',integrated_exact)
    do ib=1,batches
        write(arg,'(a,i0,a)') 'ion_orbit_batch_',ib,'.dat'
        call write_response(trim(arg),batch_results(:,:,:,ib))
    end do
    if(paired_diffusion) then
        close(closure_unit0);close(prefix_closure_unit0);close(paired_unit0)
        call write_response('ion_orbit_D0_response.dat',mean0)
        call write_response('ion_orbit_D0_prefix_response.dat',prefix_mean0)
        call write_response('ion_orbit_D0_cylinder_reference.dat',integrated_exact0)
        do ib=1,batches
            write(arg,'(a,i0,a)') 'ion_orbit_D0_batch_',ib,'.dat'
            call write_response(trim(arg),batches0(:,:,:,ib))
            write(arg,'(a,i0,a)') 'ion_orbit_D0_prefix_batch_',ib,'.dat'
            call write_response(trim(arg),prefix_batches0(:,:,:,ib))
        end do
    end if
    if(prefix_lag_nu>0) then
        close(prefix_closure_unit)
        if(raw_binary) then
            close(raw_unit)
        else
            close(paired_unit)
        end if
        call write_response('ion_orbit_prefix_response.dat',prefix_mean)
        do ib=1,batches
            write(arg,'(a,i0,a)') 'ion_orbit_prefix_batch_',ib,'.dat'
            call write_response(trim(arg),prefix_batches(:,:,:,ib))
        end do
    end if
    if(sideband_max>0) then
        ! int32 d, batches, sideband_max, mmode, orbit_mmode; complex128 mean(d,d,4,-K:K) and
        ! batches(d,d,4,batches,-K:K). Shift s weights the observation with exp(-i s theta*_GORILLA).
        open(newunit=unit,file='ion_sidebands.bin',status='new',access='stream',form='unformatted')
        write(unit) int([d,batches,sideband_max,mmode,orbit_mmode],4),sideband_mean,sideband_batches
        close(unit)
    end if
    open(newunit=diagnostics,file='ion_orbit_diagnostics.dat',status='new')
    write(diagnostics,'(a,es24.16)') 'mesh_initialization_seconds ',mesh_seconds
    write(diagnostics,'(a,es24.16)') 'response_seconds ',omp_get_wtime()-start_time
    write(diagnostics,'(a,es24.16)') 'mu_reference_cm2_s2_per_G ',mu_ref
    write(diagnostics,'(a,es24.16)') 'max_relative_magnetic_moment_error ',max_mu_error
    write(diagnostics,'(a,es24.16)') 'max_collisionless_energy_error ',max_energy_error
    write(diagnostics,'(a,es24.16)') 'max_collisionless_reversal_error ',max_reversal_error
    write(diagnostics,'(a,es24.16)') 'conservation_probes_lost ',real(probes_lost,dp)
    if(.not.cylinder_only) then
        write(diagnostics,'(a,es24.16)') 'exb_phase_rate_over_kim_omega_min ',exb_ratio_range(1)
        write(diagnostics,'(a,es24.16)') 'exb_phase_rate_over_kim_omega_max ',exb_ratio_range(2)
    end if
    if(efit) then
        write(diagnostics,'(a,es24.16)') 'start_grad_r_eff_min ',metric_range(1)
        write(diagnostics,'(a,es24.16)') 'start_grad_r_eff_max ',metric_range(2)
        write(diagnostics,'(a,es24.16)') 'start_grad_r_eff_max_rel_diff_to_mesh ',metric_mesh_difference
        if(local_kperp) write(diagnostics,'(a,i12)') 'local_kperp ',1
        if(sideband_max>0) write(diagnostics,'(a,i12)') 'sideband_max ',sideband_max
    end if
    write(diagnostics,'(a,es24.16)') 'max_radial_excursion_cm ',max_excursion
    write(diagnostics,'(a,es24.16)') 'max_phase_frequency_difference_over_nu ',max_phase_difference
    ! Written only for the drift-free diagnostic, so default outputs are unchanged.
    if(.not.cylinder_only.and..not.boole_magnetic_drift) write(diagnostics,'(a,i12)') 'magnetic_drift_disabled ',1
    ! Written only with diffusion, so legacy outputs are unchanged.
    if(anomalous_diffusion_coefficient>0) then
        write(diagnostics,'(a,es24.16)') 'anomalous_diffusion_cm2_per_s ',anomalous_diffusion_coefficient
        write(diagnostics,'(a,es24.16)') 'diffusion_step_cm ',diffusion_step_cm
        write(diagnostics,'(a,i12)') 'diffusion_kicks ',diffusion_kicks
        write(diagnostics,'(a,i12)') 'diffusion_reflections ',diffusion_reflections
        if(.not.cylinder_only) then
            write(diagnostics,'(a,es24.16)') 'diffusion_lower_boundary_cm ',diffusion_bounds(1)
            write(diagnostics,'(a,es24.16)') 'diffusion_upper_boundary_cm ',diffusion_bounds(2)
        end if
    end if
    if(diffusion_reference_check) write(diagnostics,'(a,i12)') 'diffusion_reference_check ',1
    if(paired_diffusion) write(diagnostics,'(a,i12)') 'paired_diffusion ',1
    if(sample_streams) write(diagnostics,'(a,i12)') 'sample_streams ',1
    if(full_collisions) then
        write(diagnostics,'(a,i0)') 'full_collision_kicks ',full_kicks
        write(diagnostics,'(a,i0)') 'full_collision_substeps ',full_substeps
        write(diagnostics,'(a,i0)') 'full_collision_max_substeps_per_kick ',full_max_substeps
        write(diagnostics,'(a,i0)') 'full_collision_pitch_resets ',full_pitch_resets
        write(diagnostics,'(a,i0)') 'full_collision_pitch_reflections ',full_pitch_reflections
        write(diagnostics,'(a,i0)') 'full_collision_speed_reflections ',full_speed_reflections
        write(diagnostics,'(a,i0)') 'full_collision_lost_paths ',full_lost
        write(diagnostics,'(a,es24.16)') 'full_collision_maxwellian_mean_energy_change_over_3T_over_2 ', &
            sum(weights*full_node_energy/max(full_node_weight,tiny(1.0_dp)))
        write(diagnostics,'(a,es24.16)') 'ou_maxwellian_mean_energy_change_over_3T_over_2 ', &
            sum(weights*ou_node_energy/max(ou_node_weight,tiny(1.0_dp)))
        do j=1,n_mu
            write(diagnostics,'(a,i0,4es24.16)') 'node_lambda_weight_energy_change_full_ou_',j,nodes(j), &
                weights(j),full_node_energy(j)/max(full_node_weight(j),tiny(1.0_dp)), &
                ou_node_energy(j)/max(ou_node_weight(j),tiny(1.0_dp))
        end do
        if(full_replay_check) write(diagnostics,'(a,i12)') 'full_replay_check ',1
        write(diagnostics,'(a,2es24.16)') 'full_collision_4dhh_over_kim_nu_at_sqrt2_vT_min_max ',full_rate_ratio
    end if
    ! Written only with re-entry, so legacy outputs are unchanged.
    if(radial_reentry) then
        close(reentry_unit)
        write(diagnostics,'(a,i12)') 'radial_reentries ',radial_reentries
        write(diagnostics,'(a,i12)') 'reentry_histories ',reentry_histories
        write(diagnostics,'(a,es24.16)') 'reentry_inner_flux_cm ',reentry_flux(1)
        write(diagnostics,'(a,es24.16)') 'reentry_outer_flux_cm ',reentry_flux(2)
        write(diagnostics,'(a,es24.16)') 'reentry_max_flux_shift_error_cm ',reentry_max_flux_error
        write(diagnostics,'(a,es24.16)') 'reentry_max_angle_error_rad ',reentry_max_angle_error
        write(diagnostics,'(a,es24.16)') 'reentry_max_source_phase_error_rad ',reentry_max_phase_error
    end if
    if(outer_active) then
        write(diagnostics,'(a,es24.16)') 'outer_switch_cm ',outer_switch_cm
        write(diagnostics,'(a,i12)') 'outer_histories ',outer_histories
        write(diagnostics,'(a,es24.16)') 'outer_time_fraction ',outer_outside_time/max(outer_history_time,tiny(1.0_dp))
    end if
    if(edge_loss) then
        close(edge_unit)
        write(diagnostics,'(a,i12)') 'edge_lost_inner ',edge_lost(1)
        write(diagnostics,'(a,i12)') 'edge_lost_outer ',edge_lost(2)
    end if
    if(anomalous_diffusion_coefficient>0) write(diagnostics,'(a,i12)') 'diffusion_relocations ',diffusion_relocations
    if(radial_sample_first/=1.or.radial_sample_last/=radial_samples) then
        write(diagnostics,'(a,i12)') 'radial_sample_first ',radial_sample_first
        write(diagnostics,'(a,i12)') 'radial_sample_last ',radial_sample_last
    end if
    if(prefix_lag_nu>0) then
        if(prefix_checkpoint_count/=n_mu*(radial_sample_last-radial_sample_first+1)*markers) &
            error stop 'missing marker prefix checkpoint'
        write(diagnostics,'(a,i12)') 'prefix_checkpoint_count ',prefix_checkpoint_count
    end if
    close(diagnostics)
    contains
        subroutine close_paired_partner()
            ! Same per-mu closure and outputs as the main estimator, for the D=0 partner.
            complex(dp),allocatable :: partner(:,:,:)
            integer :: b
            closure_error=0;rcond=1
            if(model==1) then
                call close_energy_response(bare0+sum(corrections0,dim=4)/batches,partner,closure_error,rcond)
                mean0=mean0+weights(imu)*(exact0+partner-cylinder_closed0);deallocate(partner)
            else
                mean0=mean0+weights(imu)*(exact0+sum(corrections0(:,:,1:4,:),dim=4)/batches)
            end if
            write(closure_unit0,'(i8,4es24.16)') imu,lambda,weights(imu),closure_error,rcond
            closure_error=0;rcond=1
            if(model==1) then
                call close_energy_response(bare0+sum(prefix_corrections0,dim=4)/batches,partner,closure_error,rcond)
                prefix_mean0=prefix_mean0+weights(imu)*(exact0+partner-cylinder_closed0);deallocate(partner)
            else
                prefix_mean0=prefix_mean0+weights(imu)*(exact0+sum(prefix_corrections0(:,:,1:4,:),dim=4)/batches)
            end if
            write(prefix_closure_unit0,'(i8,4es24.16)') imu,lambda,weights(imu),closure_error,rcond
            call write_partner_channels(0,0,bare0);call write_partner_channels(0,3,exact0)
            do b=1,batches
                call write_partner_channels(b,1,prefix_corrections0(:,:,:,b))
                call write_partner_channels(b,2,corrections0(:,:,:,b))
                if(model==1) then
                    call close_energy_response(bare0+corrections0(:,:,:,b),partner,closure_error,rcond)
                    batches0(:,:,:,b)=batches0(:,:,:,b)+weights(imu)*(exact0+partner-cylinder_closed0)
                    deallocate(partner)
                    call close_energy_response(bare0+prefix_corrections0(:,:,:,b),partner,closure_error,rcond)
                    prefix_batches0(:,:,:,b)=prefix_batches0(:,:,:,b)+weights(imu)*(exact0+partner-cylinder_closed0)
                    deallocate(partner)
                else
                    batches0(:,:,:,b)=batches0(:,:,:,b)+weights(imu)*(exact0+corrections0(:,:,1:4,b))
                    prefix_batches0(:,:,:,b)=prefix_batches0(:,:,:,b)+weights(imu)*(exact0+prefix_corrections0(:,:,1:4,b))
                end if
            end do
            flush(closure_unit0);flush(prefix_closure_unit0);flush(paired_unit0)
            deallocate(exact0,bare0)
            if(allocated(cylinder_closed0)) deallocate(cylinder_closed0)
        end subroutine
        subroutine write_partner_channels(batch_index,window_index,values)
            integer,intent(in) :: batch_index,window_index
            complex(dp),intent(in) :: values(:,:,:)
            integer :: row,column,channel
            do channel=1,size(values,3)
                do column=1,d
                    do row=1,d
                        write(paired_unit0,'(6i6,2es26.17e3)') imu,batch_index,window_index,channel,column,row, &
                            real(values(row,column,channel)),aimag(values(row,column,channel))
                    end do
                end do
            end do
        end subroutine
    end subroutine run_orbit_ion_response
    subroutine write_mu_channels(batch_index,window_index,values)
        integer,intent(in) :: batch_index,window_index
        complex(dp),intent(in) :: values(:,:,:)
        integer :: row,column,channel
        do channel=1,size(values,3)
            do column=1,d
                do row=1,d
                    write(paired_unit,'(6i6,2es26.17e3)') imu,batch_index,window_index,channel,column,row, &
                        real(values(row,column,channel)),aimag(values(row,column,channel))
                end do
            end do
        end do
    end subroutine write_mu_channels
    subroutine wave_phases(radius,offset,phase)
        ! exp(i*(wave*radius+offset)) for wave(p)=2*pi*(p-M-1)/L, from powers of one exponential
        ! outward from p=M+1 (wave=0). Equals the direct exponentials up to roundoff (about M ulp).
        real(dp),intent(in) :: radius,offset
        complex(dp),intent(out) :: phase(d)
        complex(dp) :: step
        integer :: p
        step=exp(ii*(2*pi/L)*radius)
        phase(M+1)=exp(ii*offset)
        do p=1,M
            phase(M+1+p)=phase(M+p)*step
            phase(M+1-p)=phase(M+2-p)*conjg(step)
        end do
    end subroutine wave_phases
    subroutine trace_sample(radial_index,acc,acc_prefix,acc0,acc_prefix0,sacc,accf,accf_prefix)
        ! All markers of one radial sample, projected and summed per batch. r0 and bg0 are
        ! thread-private; the sample's random stream is reseeded here (sample_streams).
        integer,intent(in) :: radial_index
        complex(dp),intent(out) :: acc(:,:,:,:),acc_prefix(:,:,:,:),acc0(:,:,:,:),acc_prefix0(:,:,:,:)
        complex(dp),intent(out) :: sacc(:,:,:,:,-sideband_max:)
        complex(dp),intent(out) :: accf(:,:,:,:),accf_prefix(:,:,:,:)
        complex(dp),allocatable :: proj(:),res(:,:,:),pres(:,:,:),res0(:,:,:),pres0(:,:,:),resf(:,:,:),presf(:,:,:)
        integer,allocatable :: sample_seed(:)
        integer :: marker,batch,channel,column,shift
        real(dp) :: theta_start,theta_weight
        complex(dp) :: factor
        allocate(proj(d),res(d,d,9),pres(d,d,9),res0(d,d,9),pres0(d,d,9),resf(d,d,9),presf(d,d,9))
        r0=bg(1,1)+(radial_index-.5_dp)*L/radial_samples+radial_sample_shift_cm
        if(sample_streams) then
            allocate(sample_seed(size(seed_array)))
            sample_seed=seed+1000003*imu+7919*radial_index
            call random_seed(put=sample_seed)
        end if
        call sample_background(r0,bg0)
        if(efit.and..not.cylinder_only) call build_theta_cdf(s_of_r(r0))
        proj=exp(-ii*wave*r0)/real(radial_samples*markers/batches,dp)
        acc=0;acc_prefix=0;acc0=0;acc_prefix0=0;sacc=0;accf=0;accf_prefix=0
        do marker=1,markers
            if(paired_diffusion) then
                call trace_marker_paired(radial_index,marker,res,pres,res0,pres0)
            else if(full_collisions) then
                call trace_marker(radial_index,marker,res,pres,theta_start,theta_weight,resf,presf)
                batch=mod(marker-1,batches)+1
                do channel=1,9
                    do column=1,d
                        accf(:,column,channel,batch)=accf(:,column,channel,batch)+proj*resf(:,column,channel)
                        accf_prefix(:,column,channel,batch)=accf_prefix(:,column,channel,batch) &
                            +proj*presf(:,column,channel)
                    end do
                end do
            else
                call trace_marker(radial_index,marker,res,pres,theta_start,theta_weight)
            end if
            batch=mod(marker-1,batches)+1
            if(paired_diffusion) then
                do channel=1,9
                    do column=1,d
                        acc0(:,column,channel,batch)=acc0(:,column,channel,batch)+proj*res0(:,column,channel)
                        acc_prefix0(:,column,channel,batch)=acc_prefix0(:,column,channel,batch) &
                            +proj*pres0(:,column,channel)
                    end do
                end do
            end if
            do channel=1,9
                do column=1,d
                    acc(:,column,channel,batch)=acc(:,column,channel,batch)+proj*res(:,column,channel)
                    if(prefix_lag_nu>0) acc_prefix(:,column,channel,batch)= &
                        acc_prefix(:,column,channel,batch)+proj*pres(:,column,channel)
                end do
            end do
            if(sideband_max>0) then
                ! Correction (actual minus theta-independent reference): unbiased for every shift.
                do shift=-sideband_max,sideband_max
                    factor=theta_weight*exp(-ii*shift*theta_start)
                    do channel=1,4
                        do column=1,d
                            sacc(:,column,channel,batch,shift)=sacc(:,column,channel,batch,shift) &
                                +factor*proj*res(:,column,channel)
                        end do
                    end do
                end do
            end if
        end do
    end subroutine trace_sample
    subroutine trace_marker(radial_index,marker_index,result,prefix_result,theta_start,theta_weight,full_change,full_change_prefix)
        integer,intent(in) :: radial_index,marker_index
        complex(dp),intent(out) :: result(d,d,9),prefix_result(d,d,9)
        ! full_collisions: deposit(Coulomb path) - deposit(OU path), full lag and prefix.
        complex(dp),intent(out),optional :: full_change(d,d,9),full_change_prefix(d,d,9)
        ! Start theta* (GORILLA) and its uniform-theta* weight 1/(2 pi p(theta0)); zero if skipped.
        real(dp),intent(out) :: theta_start,theta_weight
        real(dp) :: metric0
        real(dp) :: x(3),vpar,vperp,v0,vc,vc_old,t,dt,rand2(2),theta0,alpha0,alpha,phase_c
        real(dp) :: current_bg(14),rnow,geometric,field,field0,mu,phase_rate,end_time,zeta
        real(dp) :: prefix_time,target_time
        logical :: prefix_saved
        real(dp) :: probe_x(3),probe_vpar,probe_vperp,energy0,energy1,probe_dt,phase0,delta(3)
        complex(dp) :: actual_source(d,3),ref_source(d,3),old_actual(d,3),old_ref(d,3)
        complex(dp) :: real_integral(d,3),ref_integral(d,3),real_deposit(d,d,9),ref_deposit(d,d,9)
        logical :: initialized,probe_initialized
        integer :: cell,face,iteration,probe_cell,probe_face
        real(dp) :: ref_dr,ref_dphase,ref_radial(3),ref_helical(3)
        logical :: debugging
        real(dp) :: reentry_offset
        logical :: wrapped
        integer :: wraps
        logical :: lost,use_outer,outside
        complex(dp) :: phi_out
        integer :: loss_side,next_mark
        real(dp) :: loss_time,r_range(2),mark_dr(4)
        character(256) :: line
        ! Reference path: background bg0 and field bg0(13) are constant, so its geometry is too.
        real(dp) :: ref_gyro(d),ref_measure,ref_w
        complex(dp) :: ref_base(d)
        real(dp) :: s_target,R_inj,Z_inj
        ! Replay state (full_collisions); no initializers: these locals must not be SAVEd.
        logical :: coulomb_path,replaying,saved_initialized,record
        real(dp) :: saved_x(3),saved_vpar,saved_vperp,saved_rnow,saved_bg(14)
        integer :: saved_cell,saved_face,nsteps
        real(dp),allocatable :: steps(:,:)
        complex(dp) :: ou_integral(d,3),ou_prefix_integral(d,3)
        integer :: kicks,substeps,max_substeps,resets,reflections,speed_reflections
        real(dp) :: rate_ratio(2)
        integer(int64) :: stream
        coulomb_path=.false.;replaying=.false.;record=present(full_change);nsteps=0
        lost=.false.;loss_side=0;loss_time=-1;next_mark=1;mark_dr=0;r_range=r0;theta0=0
        theta_start=0;theta_weight=0;metric0=1
        theta_cache_valid=.false.
        use_outer=outer_active;outside=.false.;phi_out=0
        if(outer_active.and.abs(r0-rm)>outer_switch_cm) then
            result=0;prefix_result=0
            if(present(full_change)) then
                full_change=0;full_change_prefix=0
            end if
            if(prefix_lag_nu>0) then
                !$OMP ATOMIC UPDATE
                prefix_checkpoint_count=prefix_checkpoint_count+1
            end if
            return
        end if
        if(use_outer) then
            !$OMP ATOMIC UPDATE
            outer_histories=outer_histories+1
        end if
        debugging=all([imu,radial_index,marker_index]==debug_marker)
        if(debugging) then
            !$OMP CRITICAL(ion_debug)
            if(debug_unit==0) open(newunit=debug_unit,file='ion_debug_marker.dat',status='new')
            !$OMP END CRITICAL(ion_debug)
        end if
        reentry_offset=0;wrapped=.false.;wraps=0
        call random_number(rand2)
        v0=bg0(7)*sqrt(-2*log(max(rand2(1),tiny(1.0_dp))))*cos(2*pi*rand2(2))
        vpar=v0;vc=v0;t=0;phase_c=0;mu=lambda*mu_ref
        ref_dr=0;ref_dphase=0
        rnow=r0;current_bg=bg0;field0=bg0(13)
        if(.not.cylinder_only.and.efit) then
            ! EFIT: theta* from the sample's poloidal distribution, then the flux surface of r0
            ! (s corrected for the mesh's piecewise-linear psi).
            call random_number(rand2);theta0=sample_theta(rand2(1));s_target=s_of_r(r0)
            vperp=sqrt(2*mu*bg0(13))
            do iteration=1,30
                call efit_position(s_target,theta0,R_inj,Z_inj)
                x=[R_inj,2*pi*rand2(2)/n_field_periods_manual,Z_inj]
                initialized=.false.;cell=0;face=0
                call orbit_timestep_gorilla(x,vpar,vperp,0.0_dp,initialized,cell,face)
                if(cell==-1) error stop 'ion injection outside mesh'
                ! Start of the next cell search of this thread (walk instead of a slice scan).
                find_tetra_hint=cell
                rnow=flux_radius(x,cell)
                if(abs(rnow-r0)<1e-9_dp) exit
                s_target=s_target+s_of_r(r0)-s_of_r(rnow)
            end do
            if(abs(rnow-r0)>1e-8_dp) then
                !$OMP CRITICAL(ion_failure)
                write(*,'(a,8es16.8)') 'EFIT injection: r0 rnow s_target theta0 R Z psi_mesh =',r0,rnow,s_target, &
                    theta0,x(1),x(3),abs(tetra_physics(pind(cell))%Aphi1+sum(tetra_physics(pind(cell))%gAphi &
                    *(x-tetra_x1(:,cell))))
                !$OMP END CRITICAL(ion_failure)
            end if
        else if(.not.cylinder_only) then
            call random_number(rand2);theta0=2*pi*rand2(1);geometric=r0
            vperp=sqrt(2*mu*bg0(13))
            do iteration=1,5
                x=[R0_analytic_circ+geometric*cos(theta0), &
                    2*pi*rand2(2)/n_field_periods_manual,geometric*sin(theta0)]
                initialized=.false.;cell=0;face=0
                call orbit_timestep_gorilla(x,vpar,vperp,0.0_dp,initialized,cell,face)
                if(cell==-1) error stop 'ion injection outside mesh'
                rnow=flux_radius(x,cell)
                if(abs(rnow-r0)<1e-9_dp) exit
                geometric=geometric+r0-rnow
            end do
        end if
        if(.not.cylinder_only) then
            if(abs(rnow-r0)>1e-8_dp) error stop 'ion injection flux label did not converge'
            field0=bmod_func(x-tetra_x1(:,cell),cell)
            vperp=sqrt(2*mu*field0)
            initialized=.false.
            call orbit_timestep_gorilla(x,vpar,vperp,0.0_dp,initialized,cell,face)
            theta_start=theta_sfl(x,cell)
            alpha0=orbit_mmode*theta_start+orbit_nmode*n_field_periods_manual*x(2)
            if(efit) then
                metric0=radial_metric()
                call check_metric(x,cell,metric0)
                if(sideband_max>0) theta_weight=uniform_theta_weight(theta0)
            end if
            if(anomalous_diffusion_coefficient>0) call set_reference_frame(theta0,x(1))
            if(radial_index==probe_sample.and.marker_index==1) then
                probe_x=x;probe_vpar=vpar;probe_vperp=vperp
                probe_cell=cell;probe_face=face;probe_initialized=.true.
                energy0=energy_tot_func([x-tetra_x1(:,cell),vpar],-mu,cell)
                probe_dt=.01_dp/bg0(6)
                call exb_phase_check()
                call orbit_timestep_gorilla(probe_x,probe_vpar,probe_vperp,probe_dt, &
                    probe_initialized,probe_cell,probe_face)
                if(probe_cell==-1) then
                    !$OMP ATOMIC UPDATE
                    probes_lost=probes_lost+1
                else
                    energy1=energy_tot_func([probe_x-tetra_x1(:,probe_cell),probe_vpar],-mu,probe_cell)
                    !$OMP ATOMIC UPDATE
                    max_energy_error=max(max_energy_error,abs(energy1-energy0)/max(abs(energy0),tiny(1.0_dp)))
                    phase0=orbit_mmode*theta_sfl(probe_x,probe_cell)+orbit_nmode*n_field_periods_manual*probe_x(2)-alpha0
                    !$OMP ATOMIC UPDATE
                    max_phase_difference=max(max_phase_difference, &
                        abs(atan2(sin(phase0),cos(phase0))/probe_dt-bg0(4)-bg0(3)*v0)/bg0(6))
                    call orbit_timestep_gorilla(probe_x,probe_vpar,probe_vperp,-probe_dt, &
                        probe_initialized,probe_cell,probe_face)
                    if(probe_cell==-1) then
                        !$OMP ATOMIC UPDATE
                        probes_lost=probes_lost+1
                    else
                        delta=probe_x-x
                        delta(2)=merge(x(1),R0_analytic_circ,efit)/n_field_periods_manual &
                            *atan2(sin(n_field_periods_manual*delta(2)),cos(n_field_periods_manual*delta(2)))
                        !$OMP ATOMIC UPDATE
                        max_reversal_error=max(max_reversal_error,sqrt(sum(delta**2))/r0, &
                            abs(probe_vpar-vpar)/bg0(7),abs(probe_vperp-vperp)/bg0(7))
                    end if
                end if
            end if
        end if
        if(record) then
            saved_x=x;saved_vpar=vpar;saved_vperp=vperp;saved_initialized=initialized
            saved_cell=cell;saved_face=face;saved_rnow=rnow;saved_bg=current_bg
            ou_prefix_integral=0
            allocate(steps(4,256))
        end if
        call ion_mu_geometry(bg0,wave,lambda,mu_ref,bg0(13),ref_gyro,ref_measure,ref_w)
        call wave_phases(r0,0.0_dp,ref_base)
        real_integral=0;ref_integral=0
        call sources();old_actual=actual_source;old_ref=ref_source
        end_time=lag_nu/bg0(6)
        prefix_time=prefix_lag_nu/bg0(6)
        prefix_saved=prefix_lag_nu<=0
        prefix_result=0
        do while(t<end_time)
            phase_rate=max(abs(bg0(4))+abs(bg0(3))*max(abs(vc),bg0(7)), &
                abs(current_bg(4))+abs(current_bg(3))*max(abs(vpar),current_bg(7)))
            target_time=end_time
            if(.not.prefix_saved) target_time=prefix_time
            dt=min(nu_dt/max(bg0(6),current_bg(6)),phase_step/max(phase_rate,1.0_dp),target_time-t)
            vc_old=vc
            call advance(-dt/2)
            call random_number(rand2)
            zeta=sqrt(-2*log(max(rand2(1),tiny(1.0_dp))))*cos(2*pi*rand2(2))
            if(record) call record_step([dt,zeta,sqrt(-2*log(max(rand2(1),tiny(1.0_dp))))*sin(2*pi*rand2(2)),0.0_dp])
            call exact_ou_velocity(vc,bg0(7)**2,bg0(6)*dt,zeta)
            call exact_ou_velocity(vpar,current_bg(7)**2,current_bg(6)*dt,zeta)
            call advance(-dt/2)
            phase_c=phase_c-dt*(bg0(4)+bg0(3)*(vc_old+vc)/2)
            if(anomalous_diffusion_coefficient>0) call diffuse(dt)
            ! Assign the exact endpoint when the clipped final step is taken.
            if(prefix_lag_nu>0.and.dt==target_time-t) then
                t=target_time
            else
                t=t+dt
            end if
            call sources()
            if(use_outer) then
                !$OMP ATOMIC UPDATE
                outer_history_time=outer_history_time+dt
                if(outside) then
                    !$OMP ATOMIC UPDATE
                    outer_outside_time=outer_outside_time+dt
                end if
            end if
            real_integral=real_integral+dt/2*(old_actual+actual_source)
            ref_integral=ref_integral+dt/2*(old_ref+ref_source)
            old_actual=actual_source;old_ref=ref_source
            if(edge_loss) then
                ! Net displacement of the last position inside the mesh at lag/8, /4, /2 and the full lag.
                do while(next_mark<=4)
                    if(t<end_time*2.0_dp**(next_mark-4)) exit
                    mark_dr(next_mark)=rnow-r0;next_mark=next_mark+1
                end do
            end if
            if(.not.prefix_saved.and.t==prefix_time) then
                call real_deposit_at_start()
                call ion_mu_deposit(bg0,wave,lambda,mu_ref,bg0(13),v0,clight,ref_integral,ref_deposit)
                prefix_result=real_deposit-ref_deposit
                prefix_saved=.true.
                if(record) then
                    steps(4,nsteps)=1;ou_prefix_integral=real_integral
                end if
                !$OMP ATOMIC UPDATE
                prefix_checkpoint_count=prefix_checkpoint_count+1
            end if
        end do
        call real_deposit_at_start()
        call ion_mu_deposit(bg0,wave,lambda,mu_ref,bg0(13),v0,clight,ref_integral,ref_deposit)
        result=real_deposit-ref_deposit
        if(wrapped) then
            !$OMP ATOMIC UPDATE
            reentry_histories=reentry_histories+1
        end if
        ! Per-history lines are buffered per sample and written in sample order (trace_sample).
        if(edge_loss) then
            write(line,'(3i8,10es16.8,es16.8,i3)') imu,radial_index,marker_index,r0,lambda, &
                v0/bg0(7),theta0,mark_dr,r_range,merge(loss_time*bg0(6),-1.0_dp,lost),loss_side
            edge_lines=edge_lines//trim(line)//new_line('a')
        end if
        ! Per-history wrap diagnostic: net unwrapped radial displacement over the lag.
        if(radial_reentry) then
            write(line,'(3i8,4es24.16,i8)') imu,radial_index,marker_index,r0, &
                rnow+reentry_offset-r0,lambda,v0/bg0(7),wraps
            reentry_lines=reentry_lines//trim(line)//new_line('a')
        end if
        if(record) then
            if(.not.lost) then
                call ion_mu_geometry(bg0,wave,lambda,mu_ref,field0,ref_gyro,ref_measure,ref_w)
                !$OMP CRITICAL(ion_full_stats)
                ou_node_weight(imu)=ou_node_weight(imu)+ref_measure
                ou_node_energy(imu)=ou_node_energy(imu)+ref_measure*(vpar**2+vperp**2-v0**2-saved_vperp**2)/(3*bg0(7)**2)
                !$OMP END CRITICAL(ion_full_stats)
            end if
            call replay_coulomb()
        end if
    contains
        subroutine record_step(row)
            real(dp),intent(in) :: row(4)
            real(dp),allocatable :: grown(:,:)
            if(nsteps==size(steps,2)) then
                allocate(grown(4,2*nsteps));grown(:,1:nsteps)=steps;call move_alloc(grown,steps)
            end if
            nsteps=nsteps+1;steps(:,nsteps)=row
        end subroutine
        subroutine replay_coulomb()
            ! Second pass of the actual path from its post-injection state with Coulomb kicks on the
            ! OU pass's steps and draws. The cylinder path is not repeated: it cancels in the delta.
            complex(dp) :: coulomb_prefix_integral(d,3)
            real(dp) :: speed0,gyro0(d),measure0,w0
            integer :: k
            ou_integral=real_integral
            x=saved_x;vpar=saved_vpar;vperp=saved_vperp;initialized=saved_initialized
            cell=saved_cell;face=saved_face;rnow=saved_rnow;current_bg=saved_bg
            lost=.false.;outside=.false.;phi_out=0;t=0;theta_cache_valid=.false.
            ! Fresh pusher state at the saved position, as at injection.
            initialized=.false.
            call orbit_timestep_gorilla(x,vpar,vperp,0.0_dp,initialized,cell,face)
            if(cell==-1) error stop 'ion full collisions: replay start outside mesh'
            replaying=.true.;coulomb_path=.not.full_replay_check
            stream=int(seed,int64)*1000003_int64+int(imu,int64)*7919_int64 &
                +int(radial_index,int64)*104729_int64+int(marker_index,int64)*1299709_int64+97_int64
            kicks=0;substeps=0;max_substeps=0;resets=0;reflections=0;speed_reflections=0
            rate_ratio=[huge(1.0_dp),-huge(1.0_dp)]
            speed0=hypot(vpar,vperp)
            call ion_mu_geometry(bg0,wave,lambda,mu_ref,field0,gyro0,measure0,w0)
            real_integral=0;coulomb_prefix_integral=0
            call sources();old_actual=actual_source
            do k=1,nsteps
                dt=steps(1,k)
                call advance(-dt/2)
                if(.not.lost) then
                    if(full_replay_check) then
                        call exact_ou_velocity(vpar,current_bg(7)**2,current_bg(6)*dt,steps(2,k))
                    else
                        call coulomb_kick(dt,steps(2,k),steps(3,k))
                    end if
                end if
                call advance(-dt/2)
                t=t+dt
                call sources()
                real_integral=real_integral+dt/2*(old_actual+actual_source)
                old_actual=actual_source
                if(steps(4,k)>0) coulomb_prefix_integral=real_integral
            end do
            replaying=.false.;coulomb_path=.false.
            call deposit_difference(real_integral-ou_integral,full_change)
            call deposit_difference(coulomb_prefix_integral-ou_prefix_integral,full_change_prefix)
            !$OMP CRITICAL(ion_full_stats)
            full_kicks=full_kicks+kicks;full_substeps=full_substeps+substeps
            full_max_substeps=max(full_max_substeps,max_substeps)
            full_pitch_resets=full_pitch_resets+resets;full_pitch_reflections=full_pitch_reflections+reflections
            full_speed_reflections=full_speed_reflections+speed_reflections
            if(lost) then
                full_lost=full_lost+1
            else
                full_node_weight(imu)=full_node_weight(imu)+measure0
                full_node_energy(imu)=full_node_energy(imu)+measure0*(vpar**2+vperp**2-speed0**2)/(3*bg0(7)**2)
            end if
            full_rate_ratio=[min(full_rate_ratio(1),rate_ratio(1)),max(full_rate_ratio(2),rate_ratio(2))]
            !$OMP END CRITICAL(ion_full_stats)
        end subroutine
        subroutine deposit_difference(integral,out)
            complex(dp),intent(in) :: integral(d,3)
            complex(dp),intent(out) :: out(d,d,9)
            if(local_kperp) then
                call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,integral,out,metric0)
            else
                call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,integral,out)
            end if
        end subroutine
        subroutine coulomb_kick(lag_step,zeta_pitch,zeta_energy)
            ! stost mode 1 over lag_step at the current radius, energy normalised to the local
            ! T_i. Substeps keep the pitch step below full_pitch_step; a Brownian bridge splits
            ! the given draws so that their sum over the substeps reproduces the OU step's draw.
            real(dp),intent(in) :: lag_step,zeta_pitch,zeta_energy
            real(dp) :: efcolf(2),velrat(2),enrat(2),dpp(2),dhh(2),fpeff(2),v0ref,speed,z(5),dtau
            real(dp),allocatable :: xp(:),xe(:)
            integer :: nsub,j,ierr
            call ion_coulomb_rates(rnow,current_bg,v0ref,efcolf,velrat,enrat)
            call coleff(efcolf,velrat,enrat,1.0_dp,dpp,dhh,fpeff)
            rate_ratio=[min(rate_ratio(1),4*sum(dhh)*v0ref/current_bg(6)), &
                max(rate_ratio(2),4*sum(dhh)*v0ref/current_bg(6))]
            speed=hypot(vpar,vperp)
            z=0;z(4)=speed/v0ref;z(5)=vpar/speed
            call coleff(efcolf,velrat,enrat,z(4),dpp,dhh,fpeff)
            nsub=max(1,ceiling(lag_step*v0ref*2*sum(dhh)/full_pitch_step**2),ceiling(lag_step*v0ref/full_max_step))
            allocate(xp(nsub),xe(nsub))
            do j=1,nsub
                xp(j)=stream_normal(stream);xe(j)=stream_normal(stream)
            end do
            xp=zeta_pitch/sqrt(real(nsub,dp))+xp-sum(xp)/nsub
            xe=zeta_energy/sqrt(real(nsub,dp))+xe-sum(xe)/nsub
            dtau=lag_step*v0ref/nsub
            do j=1,nsub
                call stost(efcolf,velrat,enrat,z,dtau,1,ierr,randnum=[xp(j),stream_uniform(stream),xe(j)])
                if(ierr==1) error stop 'ion full collisions: pitch outside [-1,1]'
                if(mod(ierr,10)==2) resets=resets+1
                if(mod(ierr,10)==3) reflections=reflections+1
                if(ierr>=10) speed_reflections=speed_reflections+1
            end do
            kicks=kicks+1;substeps=substeps+nsub;max_substeps=max(max_substeps,nsub)
            speed=z(4)*v0ref
            vpar=speed*z(5);vperp=speed*sqrt(max(0.0_dp,1-z(5)**2))
        end subroutine
        subroutine real_deposit_at_start()
            ! Observation gyroaverage at the actual start point (local field, optionally local k_r).
            if(local_kperp) then
                call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,real_integral,real_deposit,metric0)
            else
                call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,real_integral,real_deposit)
            end if
        end subroutine
        subroutine exb_phase_check()
            ! A resting ion (v=0, mu=0) moves with E x B only; its phase rate must equal KIM's
            ! omega_E = bg0(4) in sign and, up to toroidal geometry, in size.
            real(dp) :: xe(3),ve,vpe,ratio,dphase
            integer :: ce,fe
            logical :: inite
            xe=x;ve=0;vpe=0;ce=0;fe=0;inite=.false.
            call orbit_timestep_gorilla(xe,ve,vpe,0.0_dp,inite,ce,fe)
            call orbit_timestep_gorilla(xe,ve,vpe,probe_dt,inite,ce,fe)
            if(ce==-1) return
            dphase=orbit_mmode*theta_sfl(xe,ce)+orbit_nmode*n_field_periods_manual*xe(2)-alpha0
            ratio=atan2(sin(dphase),cos(dphase))/probe_dt/bg0(4)
            !$OMP CRITICAL(ion_exb)
            exb_ratio_range=[min(exb_ratio_range(1),ratio),max(exb_ratio_range(2),ratio)]
            !$OMP END CRITICAL(ion_exb)
            if(ratio<0) error stop 'perturbation phase runs against KIM omega_E (EFIT: orbit_phase_sign; circle: theta_mirror)'
        end subroutine
        subroutine diffuse(lag_step)
            ! Diffusion acts over positive lag; backward characteristics reverse
            ! only Hamiltonian advection. The real path uses the shared mesh
            ! displacement with reflection; the virtual flat cylinder receives
            ! the same draws in its fixed tangent frame (radius and helical phase).
            real(dp),intent(in) :: lag_step
            real(dp) :: delta_t,noise(3),increment(3)
            integer :: kicks,kick
            logical :: reflected
            kicks=max(1,ceiling(2*anomalous_diffusion_coefficient*lag_step/diffusion_step_cm**2))
            delta_t=lag_step/kicks
            do kick=1,kicks
                if(cylinder_only) then
                    call getran(0,noise(1));call getran(0,noise(2));noise(3)=0
                    ref_dr=ref_dr+sqrt(2*anomalous_diffusion_coefficient*delta_t)*noise(1)
                    ref_dphase=ref_dphase+bg0(2)*sqrt(2*anomalous_diffusion_coefficient*delta_t)*noise(2)
                else
                    if(debugging) call debug_state('kick_in',t,x,vpar,cell,face)
                    call anomalous_transport_displacement(x,cell,face,delta_t,vpar,vperp, &
                        anomalous_diffusion_coefficient,rho_bounds=diffusion_bounds,recover_lost=.false., &
                        reflected=reflected,random_vector=noise,time_sign=-1.0_dp)
                    if(debugging) call debug_state('kick_out',t,x,vpar,cell,face)
                    if(cell==-1) error stop 'reflected ion diffusion displacement lost'
                    if(.not.all(ieee_is_finite(x))) error stop 'invalid ion diffusion displacement'
                    call relocate_after_kick(x,vpar,vperp,mu,initialized,cell,face)
                    if(debugging) call debug_state('relocated',t,x,vpar,cell,face)
                    if(reflected) diffusion_reflections=diffusion_reflections+1
                    ref_dr=ref_dr+sqrt(2*delta_t)*dot_product(ref_radial,noise)
                    ref_dphase=ref_dphase+sqrt(2*delta_t)*dot_product(ref_helical,noise)
                end if
                diffusion_kicks=diffusion_kicks+1
            end do
            if(.not.cylinder_only) then
                rnow=flux_radius(x,cell);call sample_background(rnow,current_bg)
                max_excursion=max(max_excursion,abs(rnow-r0))
            end if
        end subroutine
        subroutine set_reference_frame(theta,Rlocal)
            real(dp),intent(in) :: theta,Rlocal
            call noise_frame(theta,Rlocal,ref_radial,ref_helical)
        end subroutine
        subroutine advance(step)
            real(dp),intent(in) :: step
            real(dp) :: saved_x(3),saved_vpar,saved_vperp,remaining
            integer :: saved_cell,saved_face,failure_unit,last_cell
            if(cylinder_only.or.lost) return
            saved_x=x;saved_vpar=vpar;saved_vperp=vperp;saved_cell=cell;saved_face=face
            if(debugging) call debug_state('step_in',t,x,vpar,cell,face)
            call orbit_timestep_gorilla(x,vpar,vperp,step,initialized,cell,face,remaining,last_cell)
            if(debugging) call debug_state('step_out',t,x,vpar,cell,face)
            if(radial_reentry) call continue_after_reentry(remaining,step,last_cell)
            if(edge_loss.and.cell==-1) then
                ! Only a real exit through a radial boundary face ends the path; any other
                ! pusher failure still aborts below with the saved state.
                loss_side=radial_exit_side(x,last_cell,remaining,step)
                if(loss_side/=0) then
                    lost=.true.
                    if(replaying) return
                    loss_time=t
                    !$OMP ATOMIC UPDATE
                    edge_lost(loss_side)=edge_lost(loss_side)+1
                    return
                end if
            end if
            if(cell==-1) then
                !$OMP CRITICAL(ion_failure)
                open(newunit=failure_unit,file='ion_orbit_failure.dat',status='new')
                write(failure_unit,'(a)') 'GK_ION_ORBIT_FAILURE_V1'
                write(failure_unit,*) imu,radial_index,marker_index,saved_cell,saved_face
                write(failure_unit,'(7es26.17e3)') lambda,mu_ref,r0,t,step,remaining,vc
                write(failure_unit,'(5es26.17e3)') saved_x,saved_vpar,saved_vperp
                write(failure_unit,'(5es26.17e3)') x,vpar,vperp
                write(failure_unit,'(14es26.17e3)') current_bg
                close(failure_unit)
                !$OMP END CRITICAL(ion_failure)
                error stop 'ion orbit lost; state captured; no respawn boundary selected'
            end if
            rnow=flux_radius(x,cell)
            if(use_outer) outside=abs(rnow-rm)>outer_switch_cm
            if(outside) then
                call sample_outer(rnow,current_bg,phi_out)
            else
                call sample_background(rnow,current_bg)
            end if
            field=bmod_func(x-tetra_x1(:,cell),cell)
            if(.not.replaying) then
                !$OMP ATOMIC UPDATE
                max_mu_error=max(max_mu_error,abs(vperp*vperp/(2*field*mu)-1))
            end if
            ! Unwrapped radial excursion; the offset is zero without re-entry.
            !$OMP ATOMIC UPDATE
            max_excursion=max(max_excursion,abs(rnow+reentry_offset-r0))
            if(edge_loss.and..not.replaying) r_range=[min(r_range(1),rnow),max(r_range(2),rnow)]
        end subroutine
        subroutine continue_after_reentry(remaining,step,last_cell)
            ! A loss through a radial boundary continues from the periodic image for the
            ! remaining step time; any other loss is left to the caller's abort.
            real(dp),intent(inout) :: remaining
            real(dp),intent(in) :: step
            integer,intent(inout) :: last_cell
            real(dp) :: shift,rest,current_step
            integer :: side,count
            count=0;current_step=step
            do while(cell==-1)
                side=radial_exit_side(x,last_cell,remaining,current_step)
                if(side==0) return
                count=count+1
                if(count>16) error stop 'ion re-entry repeated more than 16 times within one step'
                call periodic_reentry(x,vpar,vperp,mu,initialized,cell,face,side,shift)
                reentry_offset=reentry_offset-shift;wrapped=.true.;wraps=wraps+1
                if(debugging) call debug_state('reentry',t,x,vpar,cell,face)
                if(remaining==0) return
                rest=remaining;remaining=0;current_step=rest
                call orbit_timestep_gorilla(x,vpar,vperp,rest,initialized,cell,face,remaining,last_cell)
            end do
        end subroutine
        subroutine sources()
            complex(dp) :: phase(d)
            if(anomalous_diffusion_coefficient>0) then
                phase=exp(ii*(wave*(r0+ref_dr)+phase_c+ref_dphase))
            else
                ! Without diffusion the reference radius stays r0: one exponential per step.
                phase=ref_base*exp(ii*phase_c)
            end if
            call ion_mu_source_geometry(bg0,ref_gyro,ref_w,vc,phase,clight,ref_source)
            if(cylinder_only) then
                actual_source=ref_source
                ! Check mode deposits the diffused virtual path without subtraction.
                if(diffusion_reference_check) ref_source=0
                return
            end if
            if(lost) then
                actual_source=0
                return
            end if
            alpha=orbit_mmode*theta_sfl(x,cell)+orbit_nmode*n_field_periods_manual*x(2)
            field=bmod_func(x-tetra_x1(:,cell),cell)
            call wave_phases(rnow,alpha-alpha0,phase)
            ! The Coulomb path's mu changes: its gyroaverage and w use the current mu.
            if(local_kperp) then
                ! radial_metric belongs to the theta* inversion of this position (alpha above).
                call ion_mu_source(current_bg,wave,merge(vperp**2/(2*field*mu_ref),lambda,coulomb_path),mu_ref, &
                    field,vpar,phase,clight,actual_source,radial_metric())
            else
                call ion_mu_source(current_bg,wave,merge(vperp**2/(2*field*mu_ref),lambda,coulomb_path),mu_ref, &
                    field,vpar,phase,clight,actual_source)
            end if
            if(outside) then
                ! k=0 column: phase is exp(i(alpha-alpha0)), so the Phi drive of phi_out per unit Br
                ! is phi_out times the k=0 Phi source; window Phi modes are absent here.
                actual_source(M+1,2)=actual_source(M+1,2)+phi_out*actual_source(M+1,1)
                actual_source(:,1)=0
            end if
        end subroutine
    end subroutine trace_marker

    subroutine trace_marker_paired(radial_index,marker_index,result,prefix_result,result0,prefix_result0)
        ! One marker, two real paths from the same injection: A with diffusion,
        ! B without. Both use the same collision draws on a common time grid;
        ! diffusion kicks come from a separate deterministic stream so that the
        ! collision stream stays synchronised. A's virtual cylinder receives the
        ! same kicks in its tangent frame; B's virtual cylinder is undiffused.
        use, intrinsic :: iso_fortran_env, only: int64
        integer,intent(in) :: radial_index,marker_index
        complex(dp),intent(out) :: result(d,d,9),prefix_result(d,d,9),result0(d,d,9),prefix_result0(d,d,9)
        real(dp) :: xa(3),xb(3),va,vb,vpa,vpb,v0,vc,vc_old,t,dt,rand2(2),theta0,alpha0,phase_c
        real(dp) :: bga(14),bgb(14),ra,rb,geometric,field0,mu,phase_rate,end_time,zeta,prefix_time,target_time
        real(dp) :: ref_dr,ref_dphase,ref_radial(3),ref_helical(3)
        complex(dp) :: srcA(d,3),srcB(d,3),refA(d,3),ref0(d,3),oA(d,3),oB(d,3),oRA(d,3),oR0(d,3)
        complex(dp) :: intA(d,3),intB(d,3),intRA(d,3),intR0(d,3),depA(d,d,9),depR(d,d,9)
        logical :: inita,initb,prefix_saved
        integer :: ca,fa,cb,fb,iteration
        integer(int64) :: kick_state
        call random_number(rand2)
        v0=bg0(7)*sqrt(-2*log(max(rand2(1),tiny(1.0_dp))))*cos(2*pi*rand2(2))
        va=v0;vb=v0;vc=v0;t=0;phase_c=0;mu=lambda*mu_ref;ref_dr=0;ref_dphase=0
        ra=r0;rb=r0;bga=bg0;bgb=bg0;field0=bg0(13)
        kick_state=int(seed,int64)*1000003_int64+int(imu,int64)*7919_int64 &
            +int(radial_index,int64)*104729_int64+int(marker_index,int64)*1299709_int64
        if(.not.cylinder_only) then
            call random_number(rand2);theta0=2*pi*rand2(1);geometric=r0
            vpa=sqrt(2*mu*bg0(13))
            do iteration=1,5
                xa=[R0_analytic_circ+geometric*cos(theta0),2*pi*rand2(2)/n_field_periods_manual,geometric*sin(theta0)]
                inita=.false.;ca=0;fa=0
                call orbit_timestep_gorilla(xa,va,vpa,0.0_dp,inita,ca,fa)
                if(ca==-1) error stop 'ion injection outside mesh'
                ra=flux_radius(xa,ca)
                if(abs(ra-r0)<1e-9_dp) exit
                geometric=geometric+r0-ra
            end do
            if(abs(ra-r0)>1e-8_dp) error stop 'ion injection flux label did not converge'
            field0=bmod_func(xa-tetra_x1(:,ca),ca)
            vpa=sqrt(2*mu*field0);inita=.false.
            call orbit_timestep_gorilla(xa,va,vpa,0.0_dp,inita,ca,fa)
            xb=xa;vpb=vpa;cb=ca;fb=fa;initb=.false.
            call orbit_timestep_gorilla(xb,vb,vpb,0.0_dp,initb,cb,fb)
            rb=ra;alpha0=mmode*theta_sfl(xa)+nmode*n_field_periods_manual*xa(2)
            call frame(theta0,xa(1))
        end if
        intA=0;intB=0;intRA=0;intR0=0
        call sources();oA=srcA;oB=srcB;oRA=refA;oR0=ref0
        end_time=lag_nu/bg0(6);prefix_time=prefix_lag_nu/bg0(6);prefix_saved=.false.
        prefix_result=0;prefix_result0=0
        do while(t<end_time)
            phase_rate=max(abs(bg0(4))+abs(bg0(3))*max(abs(vc),bg0(7)), &
                abs(bga(4))+abs(bga(3))*max(abs(va),bga(7)),abs(bgb(4))+abs(bgb(3))*max(abs(vb),bgb(7)))
            target_time=end_time
            if(.not.prefix_saved) target_time=prefix_time
            dt=min(nu_dt/max(bg0(6),bga(6),bgb(6)),phase_step/max(phase_rate,1.0_dp),target_time-t)
            vc_old=vc
            call step_both(-dt/2)
            call random_number(rand2)
            zeta=sqrt(-2*log(max(rand2(1),tiny(1.0_dp))))*cos(2*pi*rand2(2))
            call exact_ou_velocity(vc,bg0(7)**2,bg0(6)*dt,zeta)
            call exact_ou_velocity(va,bga(7)**2,bga(6)*dt,zeta)
            call exact_ou_velocity(vb,bgb(7)**2,bgb(6)*dt,zeta)
            call step_both(-dt/2)
            phase_c=phase_c-dt*(bg0(4)+bg0(3)*(vc_old+vc)/2)
            call diffuse_a(dt)
            if(dt==target_time-t) then
                t=target_time
            else
                t=t+dt
            end if
            call sources()
            intA=intA+dt/2*(oA+srcA);intB=intB+dt/2*(oB+srcB)
            intRA=intRA+dt/2*(oRA+refA);intR0=intR0+dt/2*(oR0+ref0)
            oA=srcA;oB=srcB;oRA=refA;oR0=ref0
            if(.not.prefix_saved.and.t==prefix_time) then
                call deposit(prefix_result,prefix_result0)
                prefix_saved=.true.;prefix_checkpoint_count=prefix_checkpoint_count+1
            end if
        end do
        call deposit(result,result0)
    contains
        subroutine deposit(withD,without)
            complex(dp),intent(out) :: withD(d,d,9),without(d,d,9)
            call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,intA,depA)
            call ion_mu_deposit(bg0,wave,lambda,mu_ref,bg0(13),v0,clight,intRA,depR)
            withD=depA-depR
            call ion_mu_deposit(bg0,wave,lambda,mu_ref,field0,v0,clight,intB,depA)
            call ion_mu_deposit(bg0,wave,lambda,mu_ref,bg0(13),v0,clight,intR0,depR)
            without=depA-depR
        end subroutine
        subroutine step_both(step)
            real(dp),intent(in) :: step
            if(cylinder_only) return
            call push(xa,va,vpa,inita,ca,fa,ra,bga,step)
            call push(xb,vb,vpb,initb,cb,fb,rb,bgb,step)
        end subroutine
        subroutine push(x,vpar,vperp,initialized,cell,face,rnow,current,step)
            real(dp),intent(inout) :: x(3),vpar,vperp,rnow,current(14)
            logical,intent(inout) :: initialized
            integer,intent(inout) :: cell,face
            real(dp),intent(in) :: step
            real(dp) :: saved_x(3),saved_vpar,saved_vperp,remaining
            integer :: saved_cell,saved_face,failure_unit
            saved_x=x;saved_vpar=vpar;saved_vperp=vperp;saved_cell=cell;saved_face=face
            call orbit_timestep_gorilla(x,vpar,vperp,step,initialized,cell,face,remaining)
            if(cell==-1) then
                open(newunit=failure_unit,file='ion_orbit_failure.dat',status='new')
                write(failure_unit,'(a)') 'GK_ION_ORBIT_FAILURE_V1'
                write(failure_unit,*) imu,radial_index,marker_index,saved_cell,saved_face
                write(failure_unit,'(7es26.17e3)') lambda,mu_ref,r0,t,step,remaining,vc
                write(failure_unit,'(5es26.17e3)') saved_x,saved_vpar,saved_vperp
                write(failure_unit,'(5es26.17e3)') x,vpar,vperp
                write(failure_unit,'(14es26.17e3)') current
                close(failure_unit)
                error stop 'ion orbit lost; state captured; no respawn boundary selected'
            end if
            rnow=flux_radius(x,cell);call sample_background(rnow,current)
            max_mu_error=max(max_mu_error,abs(vperp*vperp/(2*bmod_func(x-tetra_x1(:,cell),cell)*mu)-1))
            max_excursion=max(max_excursion,abs(rnow-r0))
        end subroutine
        subroutine diffuse_a(lag_step)
            real(dp),intent(in) :: lag_step
            real(dp) :: delta_t,noise(3),increment(3)
            integer :: kicks,kick,j
            logical :: reflected
            kicks=max(1,ceiling(2*anomalous_diffusion_coefficient*lag_step/diffusion_step_cm**2))
            delta_t=lag_step/kicks
            do kick=1,kicks
                do j=1,3
                    noise(j)=3.464102_dp*(uniform()-.5_dp)
                end do
                if(cylinder_only) then
                    ref_dr=ref_dr+sqrt(2*anomalous_diffusion_coefficient*delta_t)*noise(1)
                    ref_dphase=ref_dphase+bg0(2)*sqrt(2*anomalous_diffusion_coefficient*delta_t)*noise(2)
                else
                    call anomalous_transport_displacement(xa,ca,fa,delta_t,va,vpa, &
                        anomalous_diffusion_coefficient,rho_bounds=diffusion_bounds,recover_lost=.false., &
                        reflected=reflected,noise_in=noise,time_sign=-1.0_dp)
                    if(ca==-1) error stop 'reflected ion diffusion displacement lost'
                    if(.not.all(ieee_is_finite(xa))) error stop 'invalid ion diffusion displacement'
                    call relocate_after_kick(xa,va,vpa,mu,inita,ca,fa)
                    if(reflected) diffusion_reflections=diffusion_reflections+1
                    ref_dr=ref_dr+sqrt(2*delta_t)*dot_product(ref_radial,noise)
                    ref_dphase=ref_dphase+sqrt(2*delta_t)*dot_product(ref_helical,noise)
                end if
                diffusion_kicks=diffusion_kicks+1
            end do
            if(.not.cylinder_only) then
                ra=flux_radius(xa,ca);call sample_background(ra,bga)
                max_excursion=max(max_excursion,abs(ra-r0))
            end if
        end subroutine
        real(dp) function uniform()
            ! splitmix64; independent of the intrinsic collision stream.
            integer(int64) :: z
            kick_state=kick_state+(-7046029254386353131_int64)
            z=kick_state
            z=ieor(z,ishft(z,-30))*(-4658895280553007687_int64)
            z=ieor(z,ishft(z,-27))*(-7723592293110705685_int64)
            z=ieor(z,ishft(z,-31))
            uniform=(real(ishft(z,-11),dp)+.5_dp)*2.0_dp**(-53)
        end function
        subroutine frame(theta,Rlocal)
            real(dp),intent(in) :: theta,Rlocal
            call noise_frame(theta,Rlocal,ref_radial,ref_helical)
        end subroutine
        subroutine sources()
            complex(dp) :: phase(d)
            real(dp) :: alpha
            phase=exp(ii*(wave*(r0+ref_dr)+phase_c+ref_dphase))
            call ion_mu_source(bg0,wave,lambda,mu_ref,bg0(13),vc,phase,clight,refA)
            phase=exp(ii*(wave*r0+phase_c))
            call ion_mu_source(bg0,wave,lambda,mu_ref,bg0(13),vc,phase,clight,ref0)
            if(cylinder_only) then
                srcA=refA;srcB=ref0;return
            end if
            alpha=mmode*theta_sfl(xa)+nmode*n_field_periods_manual*xa(2)
            phase=exp(ii*(wave*ra+alpha-alpha0))
            call ion_mu_source(bga,wave,lambda,mu_ref,bmod_func(xa-tetra_x1(:,ca),ca),va,phase,clight,srcA)
            alpha=mmode*theta_sfl(xb)+nmode*n_field_periods_manual*xb(2)
            phase=exp(ii*(wave*rb+alpha-alpha0))
            call ion_mu_source(bgb,wave,lambda,mu_ref,bmod_func(xb-tetra_x1(:,cb),cb),vb,phase,clight,srcB)
        end subroutine
    end subroutine trace_marker_paired

    subroutine read_electron_background()
        ! Electron n, T on the ion background's radial grid (exchange/background.dat), for the
        ! ion-electron part of the Coulomb rates.
        integer :: u,me,ne,modele,mm,nm
        real(dp) :: le,rme,ce
        open(newunit=u,file='exchange/background.dat',status='old')
        read(u,'(a)') tag
        if(trim(tag)/='GK_BACKGROUND_V1') error stop 'full_collisions: wrong electron background format'
        read(u,*) me,ne,modele,mm,nm
        read(u,*) le,rme,ce
        if(ne/=N.or.abs(le-L)>1e-12_dp*L) error stop 'full_collisions: electron and ion backgrounds differ'
        allocate(electron_bg(N,13))
        do j=1,N
            read(u,*) electron_bg(j,:)
        end do
        close(u)
        if(maxval(abs(electron_bg(:,1)-bg(:,1)))>1e-9_dp*L) error stop 'full_collisions: radial grids differ'
        if(any(electron_bg(:,11:12)<=0).or.any(electron_bg(:,7)<=0)) error stop 'full_collisions: invalid electron background'
    end subroutine
    subroutine ion_coulomb_rates(radius,ion,v0ref,efcolf,velrat,enrat)
        ! GORILLA's collis_init for the test ion (GORILLA's species) on the ions (n_i, T_i of the given
        ! background row) and electrons (T_e of the periodized electron background, n_e = Z n_i).
        ! Energy normalised to T_i: v0ref = sqrt(2 T_i/m_i).
        real(dp),intent(in) :: radius,ion(14)
        real(dp),intent(out) :: v0ref,efcolf(2),velrat(2),enrat(2)
        real(dp) :: e(13),index,f,me,z
        integer :: lo,hi
        index=modulo(radius-electron_bg(1,1),L)*N/L
        lo=floor(index)+1;hi=mod(lo,N)+1;f=index-floor(index)
        e=(1-f)*electron_bg(lo,:)+f*electron_bg(hi,:)
        me=e(12)*ev2erg/e(7)**2;z=particle_charge/echarge
        call collis_init(particle_mass,z,[particle_mass,me],[z,-1.0_dp],[ion(11),z*ion(11)], &
            [ion(12),e(12)],ion(12),v0ref,efcolf,velrat,enrat)
    end subroutine
    real(dp) function stream_uniform(state) result(u)
        ! splitmix64 on (0,1); independent of the intrinsic stream.
        integer(int64),intent(inout) :: state
        integer(int64) :: z
        state=state+(-7046029254386353131_int64)
        z=state
        z=ieor(z,ishft(z,-30))*(-4658895280553007687_int64)
        z=ieor(z,ishft(z,-27))*(-7723592293110705685_int64)
        z=ieor(z,ishft(z,-31))
        u=(real(ishft(z,-11),dp)+.5_dp)*2.0_dp**(-53)
    end function
    real(dp) function stream_normal(state) result(x)
        integer(int64),intent(inout) :: state
        real(dp) :: u1
        u1=stream_uniform(state)
        x=sqrt(-2*log(u1))*cos(2*pi*stream_uniform(state))
    end function
    subroutine debug_state(tag,t,x,vpar,cell,face)
        ! Signed (unnormalised) face distances and the pusher's roundoff bound.
        character(*),intent(in) :: tag
        real(dp),intent(in) :: t,x(3),vpar
        integer,intent(in) :: cell,face
        real(dp) :: dist(4),bound(4),scale(3)
        integer :: l
        dist=0;bound=0
        if(cell>0) then
            scale=2*abs(x)+abs(tetra_x1(:,cell))
            do l=1,4
                dist(l)=sum(tetra_physics(pind(cell))%anorm(:,l)*(x-tetra_x1(:,cell)))
                bound(l)=sum(abs(tetra_physics(pind(cell))%anorm(:,l))*scale)+abs(tetra_physics(pind(cell))%dist_ref_vec(l))
                if(l==1) dist(l)=dist(l)+tetra_physics(pind(cell))%dist_ref
                if(l==1) bound(l)=bound(l)+abs(tetra_physics(pind(cell))%dist_ref)
            end do
            bound=8*epsilon(1.0_dp)*bound
        end if
        write(debug_unit,'(a10,es24.15,3es24.15,es24.15,2i10,8es12.3)') tag,t,x,vpar,cell,face,dist,bound
        flush(debug_unit)
    end subroutine

    integer function radial_exit_side(x,last_cell,remaining,step) result(side)
        ! 1/2 for a real exit through the inner/outer radial boundary, else 0. The exit point
        ! must lie on a neighbourless face of the last pushed cell within that face's roundoff
        ! bound (same construction as the pusher's face_distance_roundoff, with x1 standing in
        ! for the start position), and the remaining time must not reverse or exceed the step.
        ! Internal pusher aborts (troubleshooting, no root, stagnant or time-reversal guards)
        ! fail this test and fall through to the caller's abort with the saved state.
        real(dp),intent(in) :: x(3),remaining,step
        integer,intent(in) :: last_cell
        real(dp) :: g,distance,bound,d,b,z(3)
        integer :: f
        side=0;distance=0;bound=-1
        if(last_cell<1) return
        z=x-tetra_x1(:,last_cell)
        do f=1,4
            if(tetra_grid(last_cell)%neighbour_tetr(f)/=-1) cycle
            d=sum(tetra_physics(pind(last_cell))%anorm(:,f)*z)
            if(f==1) d=d+tetra_physics(pind(last_cell))%dist_ref
            b=sum(abs(tetra_physics(pind(last_cell))%anorm(:,f))*(2*abs(tetra_x1(:,last_cell))+abs(z)))
            if(f==1) b=b+abs(tetra_physics(pind(last_cell))%dist_ref)
            b=8*epsilon(1.0_dp)*(b+abs(tetra_physics(pind(last_cell))%dist_ref_vec(f)))
            if(bound<0.or.abs(d)<abs(distance)) then
                distance=d;bound=b
            end if
        end do
        if(.not.reentry_exit_accepted(distance,bound,remaining,step)) return
        if(efit) then
            g=flux_radius(x,last_cell)
        else
            g=sqrt((x(1)-R0_analytic_circ)**2+x(3)**2)
        end if
        side=merge(1,2,g<(reentry_vertex(1)+reentry_vertex(2))/2)
    end function
    subroutine periodic_reentry(x,vpar,vperp,mu,initialized,cell,face,side,shift)
        ! KIM's window repeats with period L, as do the exported source coefficients
        ! (sample_background). A marker leaving through a radial boundary continues from its
        ! image: flux label shifted by exactly +/-L; theta*, phi, v_par and mu unchanged, so the
        ! source phase k_p r + m theta* + n F phi is continuous. Only the equilibrium jumps.
        real(dp),intent(inout) :: x(3),vpar,vperp
        real(dp),intent(in) :: mu
        logical,intent(inout) :: initialized
        integer,intent(inout) :: cell,face
        integer,intent(in) :: side
        real(dp),intent(out) :: shift
        real(dp) :: target,thetas,alpha_old,alpha_new,geometric,eps,angle,xt(3),vp,err,rnew,dphase(d)
        integer :: iteration,c,f
        logical :: init
        shift=merge(L,-L,side==1);target=reentry_flux(side)+shift
        thetas=theta_sfl(x);alpha_old=mmode*thetas+nmode*n_field_periods_manual*x(2)
        geometric=sqrt((x(1)-R0_analytic_circ)**2+x(3)**2)+shift
        err=huge(1.0_dp)
        do iteration=1,20
            eps=geometric/R0_analytic_circ
            ! Inverse of theta_sfl at this geometric radius.
            angle=2*atan2(sqrt(1+eps)*sin(thetas/2),sqrt(1-eps)*cos(thetas/2))
            xt=[R0_analytic_circ+geometric*cos(angle),x(2),geometric*sin(angle)]
            init=.false.;c=0;f=0;vp=vpar
            call orbit_timestep_gorilla(xt,vp,vperp,0.0_dp,init,c,f)
            if(c==-1) error stop 'ion re-entry image outside mesh'
            err=flux_radius(xt,c)-target
            if(abs(err)<=1e-11_dp) exit
            geometric=geometric-err
        end do
        if(abs(err)>1e-11_dp) error stop 'ion re-entry flux label did not converge'
        x=xt;cell=c;face=f
        vperp=sqrt(2*mu*bmod_func(x-tetra_x1(:,cell),cell))
        initialized=.false.;vp=vpar
        call orbit_timestep_gorilla(x,vp,vperp,0.0_dp,initialized,cell,face)
        if(cell==-1.or.vp/=vpar) error stop 'ion re-entry initialization changed the marker'
        rnew=flux_radius(x,cell)
        alpha_new=mmode*theta_sfl(x)+nmode*n_field_periods_manual*x(2)
        dphase=wave*(rnew-reentry_flux(side))+alpha_new-alpha_old
        !$OMP ATOMIC UPDATE
        reentry_max_flux_error=max(reentry_max_flux_error,abs(rnew-target))
        !$OMP ATOMIC UPDATE
        reentry_max_angle_error=max(reentry_max_angle_error, &
            abs(atan2(sin(theta_sfl(x)-thetas),cos(theta_sfl(x)-thetas))))
        !$OMP ATOMIC UPDATE
        reentry_max_phase_error=max(reentry_max_phase_error,maxval(abs(atan2(sin(dphase),cos(dphase)))))
        !$OMP ATOMIC UPDATE
        radial_reentries=radial_reentries+1
    end subroutine
    subroutine relocate_after_kick(x,vpar,vperp,mu,initialized,cell,face)
        ! The straight-line diffusion displacement can end a numerical hair
        ! outside the face it reports as the entry face. The pusher never exits
        ! through its entry face, so a marker there whose Hamiltonian velocity
        ! points outward cannot proceed. Geometrically it lies in the neighbour
        ! across that face: hand it over with the pusher's own mesh logic
        ! (including periodic shifts). Position, time, velocity and mu unchanged.
        ! (A velocity-disambiguated cell search does not suffice: it can return
        ! the same cell when E x B dominates the face-normal velocity.)
        real(dp),intent(inout) :: x(3),vpar,vperp
        real(dp),intent(in) :: mu
        logical,intent(inout) :: initialized
        integer,intent(inout) :: cell,face
        real(dp) :: distance
        integer :: neighbour,iper
        if(face==0) return
        distance=sum(tetra_physics(pind(cell))%anorm(:,face)*(x-tetra_x1(:,cell)))
        if(face==1) distance=distance+tetra_physics(pind(cell))%dist_ref
        ! Within the kick's face-convergence tolerance (1e-10 dist_ref), the
        ! displacement routine already chose the cell from the traced-time normal
        ! velocity; a handover there would undo that choice. Only a marker
        ! outside its entry face beyond that tolerance belongs to the neighbour.
        if(distance>=-1.0e-10_dp*abs(tetra_physics(pind(cell))%dist_ref)) return
        call pusher_handover2neighbour(cell,neighbour,face,x,iper)
        if(neighbour<1) error stop 'ion diffusion handover across the mesh boundary'
        cell=neighbour
        diffusion_relocations=diffusion_relocations+1
    end subroutine

    subroutine noise_frame(theta,Rlocal,radial,helical)
        ! Noise-space vectors of the flat virtual cylinder at injection: the
        ! radial displacement is radial.xi*sqrt(2 dt) and the helical phase
        ! helical.xi*sqrt(2 dt), for the same three unit-variance draws xi as the
        ! real kick. Start from the injection Cholesky factor (maximal correlation
        ! with the real path), then orthonormalise in noise space so the virtual
        ! covariance is exactly D and D*ks^2 with zero cross term. The (R,phi,Z)
        ! factor carries roundoff from the 1/R^2 metric range; the check only
        ! rejects a gross frame error.
        real(dp),intent(in) :: theta,Rlocal
        real(dp),intent(out) :: radial(3),helical(3)
        real(dp) :: a,c,htheta,hphi,norm,h(3),s,co,factor(3,3),rr,hh
        a=mmode/r0;c=nmode*n_field_periods_manual/R0_analytic_circ
        htheta=(a*bg0(3)-c*bg0(2))/(a*a+c*c);hphi=(c*bg0(3)+a*bg0(2))/(a*a+c*c)
        norm=sqrt(htheta*htheta+hphi*hphi);htheta=htheta/norm;hphi=hphi/norm
        s=sin(theta);co=cos(theta);h=[-htheta*s,hphi/Rlocal,htheta*co]
        call compute_diffusion_cholesky(h,Rlocal,anomalous_diffusion_coefficient,factor)
        radial=matmul(transpose(factor),[co,0.0_dp,s])
        helical=matmul(transpose(factor),bg0(2)*[-hphi*s,-htheta*Rlocal,hphi*co])
        rr=sum(radial**2);hh=sum(helical**2)
        if(abs(rr/anomalous_diffusion_coefficient-1)>1e-3_dp.or. &
            abs(hh/(anomalous_diffusion_coefficient*bg0(2)**2)-1)>1e-3_dp.or. &
            abs(dot_product(radial,helical))>1e-3_dp*sqrt(rr*hh)) &
            error stop 'ion diffusion reference frame is not the perpendicular tangent frame'
        radial=radial*sqrt(anomalous_diffusion_coefficient/rr)
        helical=helical-dot_product(helical,radial)/anomalous_diffusion_coefficient*radial
        helical=helical*abs(bg0(2))*sqrt(anomalous_diffusion_coefficient/sum(helical**2))
    end subroutine

    subroutine read_outer_field()
        ! GK_ION_OUTER_FIELD_V1: count line, then rows r, 14 background columns, Re/Im phi_out per unit Br.
        integer :: u,j
        real(dp) :: row(17)
        character(64) :: head
        open(newunit=u,file=trim(outer_field_file),status='old')
        read(u,'(a)') head
        if(trim(head)/='GK_ION_OUTER_FIELD_V1') error stop 'wrong outer field format'
        read(u,*) outer_points
        if(outer_points<2) error stop 'outer field needs at least two points'
        allocate(outer_bg(outer_points,14),outer_phi(outer_points))
        do j=1,outer_points
            read(u,*) row
            outer_bg(j,:)=row(2:15);outer_phi(j)=cmplx(row(16),row(17),dp)
            if(row(1)/=row(2)) error stop 'outer field radius column mismatch'
        end do
        close(u)
        if(.not.all(ieee_is_finite(outer_bg)).or..not.all(ieee_is_finite(real(outer_phi))) &
            .or..not.all(ieee_is_finite(aimag(outer_phi)))) error stop 'nonfinite outer field'
        if(any(outer_bg(2:,1)<=outer_bg(:outer_points-1,1))) error stop 'outer field radii must increase'
        if(any(outer_bg(:,5:7)<=0).or.any(outer_bg(:,8)==0).or.any(outer_bg(:,13)<=0)) &
            error stop 'invalid outer thermal parameters'
    end subroutine
    subroutine sample_outer(radius,result,potential)
        ! Linear, non-periodic interpolation; leaving the table is an error, not a clamp.
        real(dp),intent(in) :: radius
        real(dp),intent(out) :: result(14)
        complex(dp),intent(out) :: potential
        real(dp) :: f
        integer :: lo,hi,mid
        if(radius<outer_bg(1,1).or.radius>outer_bg(outer_points,1)) error stop 'radius outside outer field table'
        lo=1;hi=outer_points
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(outer_bg(mid,1)<=radius) then
                lo=mid
            else
                hi=mid
            end if
        end do
        f=(radius-outer_bg(lo,1))/(outer_bg(hi,1)-outer_bg(lo,1))
        result=(1-f)*outer_bg(lo,:)+f*outer_bg(hi,:);result(1)=radius
        potential=(1-f)*outer_phi(lo)+f*outer_phi(hi)
    end subroutine
    subroutine sample_background(radius,result)
        real(dp),intent(in) :: radius
        real(dp),intent(out) :: result(14)
        real(dp) :: index,f
        integer :: lo,hi
        index=modulo(radius-bg(1,1),L)*N/L
        lo=floor(index)+1;hi=mod(lo,N)+1;f=index-floor(index)
        result=(1-f)*bg(lo,:)+f*bg(hi,:);result(1)=radius
    end subroutine
    real(dp) function flux_radius(position,cell) result(radius)
        real(dp),intent(in) :: position(3)
        integer,intent(in) :: cell
        radius=flux_label(abs(tetra_physics(pind(cell))%Aphi1+sum(tetra_physics(pind(cell))%gAphi*(position-tetra_x1(:,cell)))))
    end function
    real(dp) function flux_label(psi) result(radius)
        real(dp),intent(in) :: psi
        real(dp) :: f
        integer :: lo,hi,mid
        if(psi<flux_psi(1).or.psi>flux_psi(flux_points)) error stop 'ion flux radius outside mapping'
        lo=1;hi=flux_points
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(flux_psi(mid)>psi) then
                hi=mid
            else
                lo=mid
            end if
        end do
        f=(psi-flux_psi(lo))/(flux_psi(hi)-flux_psi(lo))
        radius=flux_r(lo)+f*(flux_r(hi)-flux_r(lo))
    end function
    real(dp) function theta_sfl(position,cell) result(theta)
        real(dp),intent(in) :: position(3)
        integer,intent(in),optional :: cell
        real(dp) :: angle,eps,radius
        if(efit) then
            if(.not.present(cell)) error stop 'EFIT theta* needs the cell'
            theta=theta_star(position,cell)
            return
        end if
        radius=sqrt((position(1)-R0_analytic_circ)**2+position(3)**2)
        angle=atan2(position(3),position(1)-R0_analytic_circ);eps=radius/R0_analytic_circ
        theta=2*atan2(sqrt(1-eps)*sin(angle/2),sqrt(1+eps)*cos(angle/2))
    end function
    subroutine read_flux_table()
        ! ion_flux_table.dat (ion_orbit_inputs.py): psipol_max, psitor_max of the GORILLA flux
        ! functions it was made from, then flux_points rows |psi_pol|, KIM r_eff [cm], s, q.
        real(dp) :: pmax,tmax,q
        integer :: u,rows
        open(newunit=u,file='ion_flux_table.dat',status='old')
        read(u,*);read(u,*) pmax,tmax,rows
        if(rows/=flux_points) error stop 'ion_flux_table.dat has the wrong number of rows'
        do j=1,flux_points
            read(u,*) flux_psi(j),flux_r(j),flux_s(j),q
        end do
        close(u)
        ! The table must come from this run's equilibrium processing (preload_for_SYNCH output).
        if(abs(pmax/abs(psipol_max)-1)>1e-10_dp.or.abs(tmax/abs(psitor_max)-1)>1e-10_dp) &
            error stop 'ion_flux_table.dat does not match this run''s flux_functions.dat'
        if(any(flux_psi(2:)<=flux_psi(:flux_points-1)).or.any(flux_r(2:)<=flux_r(:flux_points-1))) &
            error stop 'ion_flux_table.dat is not monotonic'
    end subroutine read_flux_table
    real(dp) function s_of_r(radius) result(s)
        real(dp),intent(in) :: radius
        s=interp_table(radius,flux_r,flux_s)
    end function
    real(dp) function r_of_s(s) result(radius)
        real(dp),intent(in) :: s
        radius=interp_table(s,flux_s,flux_r)
    end function
    real(dp) function interp_table(x,xs,ys) result(y)
        real(dp),intent(in) :: x,xs(:),ys(:)
        integer :: lo,hi,mid
        if(x<xs(1).or.x>xs(size(xs))) error stop 'EFIT flux table lookup outside its range'
        lo=1;hi=size(xs)
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(xs(mid)>x) then
                hi=mid
            else
                lo=mid
            end if
        end do
        y=ys(lo)+(x-xs(lo))/(xs(hi)-xs(lo))*(ys(hi)-ys(lo))
    end function
    subroutine efit_position(s,theta,R,Z)
        real(dp),intent(in) :: s,theta
        real(dp),intent(out) :: R,Z
        real(dp) :: sv,psi,q,dq,sqrtg,b,db,dRs,dRt,dZs,dZt
        sv=s
        call magdata_in_symfluxcoord_ext(1,sv,psi,theta,q,dq,sqrtg,b,db,R,dRs,dRt,Z,dZs,dZt)
    end subroutine
    real(dp) function theta_star(position,cell) result(theta)
        ! Straight-field-line angle of a mesh position: damped Newton on (R,Z)(s,theta*) of the
        ! symmetry-flux-coordinate tables. Starts, in order: the marker's previous (s,theta*), the
        ! cell vertex nearest in (R,Z), the mean of the cell's vertices.
        real(dp),intent(in) :: position(3)
        integer,intent(in) :: cell
        real(dp) :: sv,best,d2,t1,tk
        integer :: k,start,nearest,knot
        logical :: ok
        do start=1,3
            select case(start)
            case(1)
                if(.not.theta_cache_valid) cycle
                sv=theta_cache(1);theta=theta_cache(2)
            case(2)
                best=huge(1.0_dp);nearest=1
                do k=1,4
                    knot=tetra_grid(cell)%ind_knot(k)
                    d2=(verts_rphiz(1,knot)-position(1))**2+(verts_rphiz(3,knot)-position(3))**2
                    if(d2<best) then
                        best=d2;nearest=k
                    end if
                end do
                sv=verts_sthetaphi(1,tetra_grid(cell)%ind_knot(nearest))
                theta=verts_sthetaphi(2,tetra_grid(cell)%ind_knot(nearest))
            case(3)
                sv=0;theta=0
                t1=verts_sthetaphi(2,tetra_grid(cell)%ind_knot(1))
                do k=1,4
                    tk=verts_sthetaphi(2,tetra_grid(cell)%ind_knot(k))
                    sv=sv+verts_sthetaphi(1,tetra_grid(cell)%ind_knot(k))/4
                    theta=theta+(tk-2*pi*anint((tk-t1)/(2*pi)))/4
                end do
            end select
            call newton_theta(position,sv,theta,ok)
            if(ok) then
                theta=modulo(theta,2*pi)
                theta_cache=[sv,theta];theta_cache_valid=.true.
                return
            end if
        end do
        !$OMP CRITICAL(ion_failure)
        write(*,'(a,i10,3es24.16)') 'EFIT theta* failure: cell, R, phi, Z =',cell,position
        !$OMP END CRITICAL(ion_failure)
        error stop 'EFIT theta* inversion did not converge'
    end function
    subroutine newton_theta(position,s,theta,ok)
        ! Solve (R,Z)(s,theta*) = (R,Z) of position; steps limited to 0.02 in s and 0.3 rad in theta*.
        real(dp),intent(in) :: position(3)
        real(dp),intent(inout) :: s,theta
        logical,intent(out) :: ok
        real(dp) :: psi,q,dq,sqrtg,b,db,R,Z,dRs,dRt,dZs,dZt,det,ds,dth,f
        integer :: it
        ok=.false.
        do it=1,60
            call magdata_in_symfluxcoord_ext(1,s,psi,theta,q,dq,sqrtg,b,db,R,dRs,dRt,Z,dZs,dZt)
            det=dRs*dZt-dRt*dZs
            if(det==0.or..not.ieee_is_finite(det)) return
            ds=(dZt*(R-position(1))-dRt*(Z-position(3)))/det
            dth=(dRs*(Z-position(3))-dZs*(R-position(1)))/det
            f=min(1.0_dp,0.02_dp/max(abs(ds),tiny(1.0_dp)),0.3_dp/max(abs(dth),tiny(1.0_dp)))
            s=s-f*ds;theta=theta-f*dth
            if(f==1.and.abs(dth)<1e-12_dp.and.abs(ds)<1e-13_dp) then
                ok=s>0.and.s<1.05_dp
                ! |grad s| in the poloidal plane from the inverse of d(R,Z)/d(s,theta*).
                last_grad_s=sqrt(dRt**2+dZt**2)/abs(det)
                return
            end if
        end do
    end subroutine
    subroutine build_theta_cdf(s)
        ! Cumulative poloidal distribution on the surface s at theta_table_points+1 theta* nodes:
        ! weight dvartheta/dtheta* (uniform geometric angle about the magnetic axis) or sqrt(g).
        real(dp),intent(in) :: s
        real(dp) :: sv,psi,theta,q,dq,sqrtg,b,db,R,Z,dRs,dRt,dZs,dZt,w(0:theta_table_points)
        integer :: k
        if(allocated(theta_cdf)) deallocate(theta_cdf)
        allocate(theta_cdf(0:theta_table_points))
        do k=0,theta_table_points
            sv=s;theta=2*pi*k/theta_table_points
            call magdata_in_symfluxcoord_ext(1,sv,psi,theta,q,dq,sqrtg,b,db,R,dRs,dRt,Z,dZs,dZt)
            if(poloidal_sampling==2) then
                w(k)=abs(sqrtg)
            else
                w(k)=abs(((R-raxis)*dZt-(Z-zaxis)*dRt)/((R-raxis)**2+(Z-zaxis)**2))
            end if
        end do
        theta_cdf(0)=0
        do k=1,theta_table_points
            theta_cdf(k)=theta_cdf(k-1)+(w(k-1)+w(k))/2
        end do
        theta_cdf=theta_cdf/theta_cdf(theta_table_points)
    end subroutine
    real(dp) function sample_theta(u) result(theta)
        real(dp),intent(in) :: u
        integer :: lo,hi,mid
        lo=0;hi=theta_table_points
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(theta_cdf(mid)>u) then
                hi=mid
            else
                lo=mid
            end if
        end do
        theta=2*pi*(lo+(u-theta_cdf(lo))/(theta_cdf(hi)-theta_cdf(lo)))/theta_table_points
    end function
    real(dp) function radial_metric() result(g)
        ! |grad r_eff| at this thread's last theta* inversion: |grad s| times dr_eff/ds of the
        ! flux-table segment containing its s.
        integer :: lo,hi,mid
        if(theta_cache(1)<flux_s(1).or.theta_cache(1)>flux_s(flux_points)) &
            error stop 'EFIT metric: s outside the flux table'
        lo=1;hi=flux_points
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(flux_s(mid)>theta_cache(1)) then
                hi=mid
            else
                lo=mid
            end if
        end do
        g=last_grad_s*(flux_r(hi)-flux_r(lo))/(flux_s(hi)-flux_s(lo))
    end function
    subroutine check_metric(position,cell,metric)
        ! Independent check: the mesh's piecewise-linear psi gives |grad psi| dr_eff/dpsi.
        real(dp),intent(in) :: position(3),metric
        integer,intent(in) :: cell
        real(dp) :: grad(3),psi,mesh
        integer :: lo,hi,mid
        grad=tetra_physics(pind(cell))%gAphi
        psi=abs(tetra_physics(pind(cell))%Aphi1+sum(grad*(position-tetra_x1(:,cell))))
        lo=1;hi=flux_points
        do while(hi-lo>1)
            mid=(lo+hi)/2
            if(flux_psi(mid)>psi) then
                hi=mid
            else
                lo=mid
            end if
        end do
        mesh=sqrt(grad(1)**2+(grad(2)/position(1))**2+grad(3)**2)*(flux_r(hi)-flux_r(lo))/(flux_psi(hi)-flux_psi(lo))
        !$OMP CRITICAL(ion_metric)
        metric_range=[min(metric_range(1),metric),max(metric_range(2),metric)]
        metric_mesh_difference=max(metric_mesh_difference,abs(mesh/metric-1))
        !$OMP END CRITICAL(ion_metric)
    end subroutine
    real(dp) function uniform_theta_weight(theta) result(w)
        ! 1/(2 pi p(theta)) for the sampling density p of build_theta_cdf: weights that turn the
        ! marker average into a uniform average over theta*.
        real(dp),intent(in) :: theta
        integer :: lo
        lo=min(int(modulo(theta,2*pi)/(2*pi)*theta_table_points),theta_table_points-1)
        w=1/(theta_table_points*(theta_cdf(lo+1)-theta_cdf(lo)))
    end function
    subroutine write_response(path,result)
        character(*),intent(in) :: path
        complex(dp),intent(in) :: result(:,:,:)
        integer :: u,row,col,k,j
        if(.not.all(ieee_is_finite(real(result))).or..not.all(ieee_is_finite(aimag(result)))) &
            error stop 'nonfinite ion orbit response'
        open(newunit=u,file=path,status='new')
        write(u,'(a)') 'GK_ION_RESPONSE_V1'
        write(u,*) M,N,model,mmode,nmode,species
        write(u,'(3es26.17e3)') L,rm,clight
        do j=1,N;write(u,'(14es26.17e3)') bg(j,:);end do
        do k=1,4
            do col=1,d
                do row=1,d
                    write(u,'(2es26.17e3)') real(result(row,col,k)),aimag(result(row,col,k))
                end do
            end do
        end do
        close(u)
    end subroutine
end module

program gorilla_orbit_ion_response
    use orbit_ion_response_driver_mod, only: run_orbit_ion_response
    implicit none
    call run_orbit_ion_response()
end program
