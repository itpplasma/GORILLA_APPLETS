module collis_ions

      use, intrinsic :: iso_fortran_env, only: dp => real64

implicit none

! Global multiplicative scaling on the collisional rates (dpp, dhh, fpeff) used
! in stost. Default 1.0 (no change). Set at runtime from the namelist to
! benchmark against external collision-frequency conventions (e.g. KIM nu_e).
real(dp), public :: nu_scale_factor = 1.0_dp
! OU operator (iswmode = 5): if > 0, the step is dtau = ou_nu_dtau / nu (capped
! by tau) and v_par is advanced with the exact OU transition (Gaussian
! increment) instead of the Euler-Maruyama step with a uniform increment.
real(dp), public :: ou_nu_dtau = 0.0_dp
! OU operator with ou_maxwell: the rate nu(p) is frozen below the speed
! ou_p_floor * sqrt(T/m) (nu diverges as p**-3 for p -> 0; without the floor the
! end-point noise rule gives rare, very large kicks to the slowest markers).
real(dp), public :: ou_p_floor = 0.3_dp
! OU operator with ou_maxwell: upper limit of nu*dtau per substep (the default
! substep, nu*dtau ~ 0.02, leaves the parallel temperature 2 % low).
real(dp), public :: ou_maxwell_nudt = 0.005_dp

contains
! Shared exact OU transition. xi is one standard normal variate; the caller
! controls random streams so paired characteristics use identical collisions.
subroutine exact_ou_velocity(velocity, variance, nu_dt, xi)
    real(dp), intent(inout) :: velocity
    real(dp), intent(in) :: variance, nu_dt, xi
    real(dp) :: decay, noise_variance
    decay = exp(-nu_dt)
    ! Stable small-step evaluation of 1-exp(-2 nu dt).
    if (nu_dt < 1e-5_dp) then
        noise_variance = 2*nu_dt*(1-nu_dt+2*nu_dt**2/3)
    else
        noise_variance = 1-decay**2
    end if
    velocity = velocity*decay + sqrt(variance*noise_variance)*xi
end subroutine exact_ou_velocity

!
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine coleff(efcolf,velrat,enrat,p,dpp_vec,dhh_vec,fpeff_vec)

!  Computes local values of dimensionless contravariant components
!  of collisional diffusion tensor and friction force for nonrelativistic
!  plasma. Backgound temperature is the same for all sorts.
!
!     Input variables:
!        formal: p      - dimensionless momentum module (p/(sqrt(2)*p_T) (=v0)
!        common: efcolf - dmls collision frequencies
!                velrat - ratio of test species thermal velocity to
!                         background species thermal velocity
!     Output variables:
!        formal: dpp    - dimensionless momentum module diffusion
!                         coefficient
!                dhh    - dimensionless pitch angle diffusion coeff.
!                fpeff  - effective dimensionless drag force (prop. to linear
!                         deviation in Fokker-Planck eq.)

  integer :: i, n
  real(dp), dimension(:), intent(in) :: efcolf,velrat,enrat
  real(dp), dimension(:), intent(out) :: dpp_vec,dhh_vec,fpeff_vec
  real(dp) :: p,plim,xbeta,dpd

  plim=max(p,1.d-8)
  n = size(efcolf)

  do i=1,n
    xbeta=p*velrat(i)

    call onseff(xbeta,dpp_vec(i),dhh_vec(i),dpd)

    fpeff_vec(i) = (dpd/plim-2.0*dpp_vec(i)*p*enrat(i))*efcolf(i)
    dpp_vec(i) = dpp_vec(i)*efcolf(i)
    dhh_vec(i) = dhh_vec(i)*efcolf(i)
  enddo

  dhh_vec = dhh_vec/plim**2

end subroutine coleff
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine onseff(v,dp,dh,dpd)

!  dp - dimensionless dpp
!  dh - dhh*p^2     (p - dmls)
!  dpd - (1/p)(d/dp)p^2*dp   (p - dmls)

! square root of pi
  double precision, parameter :: sqp=1.7724538d0
! cons=4./(3.*sqrt(pi))
  double precision, parameter :: cons=.75225278d0
  double precision :: v,dp,dh,dpd,v2,v3,ex,er

  v2=v**2
  v3=v2*v
  if(v.lt.0.01d0) then
    dp=cons*(1.d0-0.6d0*v2)
    dh=cons*(1.d0-0.2d0*v2)
    dpd=2.d0*cons*(1.d0-1.2d0*v2)
  elseif(v.gt.6.d0) then
    dp=1.d0/v3
    dh=(1.d0-0.5d0/v2)/v
    dpd=-1.d0/v3
  else
    ex=exp(-v2)/sqp
    er=erf(v)
    dp=er/v3-2.d0*ex/v2
    dh=er*(1.d0-0.5d0/v2)/v+ex/v2
    dpd=4.d0*ex-dp
  endif

end subroutine onseff

subroutine collis_init(m1,Z1,m,Z,dens,temp,e0,v0,efcolf,velrat,enrat)

!   Performs precomputation of the constants for Coulomb collision
!   operator for test particles colliding with n-1 sorts of ions and with electrons
!
!   Normalisation: test particle velocity is normalized by v0,
!   time is multiplied with v0 and has a meaning of free path of test
!   particle with v0. Respectively, collision frequencies have the meaning of inverse
!   mean free paths.
!
!   Input variables:
!        formal: m1,Z1         - mass and charge number of the colliding particle
!                m             - mass of the ion species (n entries) (where n is the number of particle species 
!                                with which the test particle collides)
!                Z             - charge numbers of these species (n entries)
!                dens          - densities of ion species and electrons (n entries), 1/cm**3
!                temp          - temperatures of ion species and electrons (n entries), eV
!                e0            - test particle energy used for normalisation, eV
!   Output variables:
!        formal: v0            - test particle velocity corresponding to e0, cm/s
!                efcolf        - normalized collision frequencies (n entries)
!                velrat        - ratio of v0 to the background particle thermal velocity $v_{t}=\sqrt(2T/m)$ (n entries)
!                enrat         - ratio of e0 to the background species energy (n entries)

  use constants, only: ev2erg, pi, echarge

  integer :: n,i, i_end, i_e
  real(dp), dimension(:) :: m,Z,dens,temp,efcolf,velrat,enrat
  real(dp), dimension(:), allocatable :: lambda
  real(dp) :: m1,Z1,e0, v0, frecol_base

  n = size(temp)
  allocate(lambda(n))

  v0=sqrt(2.d0*e0*ev2erg/m1)
  frecol_base = 2.d0*pi*echarge**4*Z1**2/(m1**2*v0**3)

  !background electrons (first species with negative charge), 0 if there are none
  i_e = 0
  do i = n,1,-1
    if (Z(i).lt.0.d0) i_e = i
  enddo

  do i = 1,n
    if ((Z1.lt.0.d0) .and. (Z(i).gt.0.d0) .and. (i_e.gt.0)) then
      !electron test particle on background ions: the e-i Coulomb logarithm needs the electron
      !temperature and density (the ion species' own temp(i) was used for both before)
      call lambda_alpha_beta(Z1, Z(i), m1, m(i), temp(i_e), temp(i), dens(i_e), dens(i), lambda(i))
    else
      call lambda_alpha_beta(Z1, Z(i), m1, m(i), temp(i), temp(i), dens(i), dens(i), lambda(i))
    endif
    enrat(i)=e0/temp(i)
    velrat(i)=v0/sqrt(2.d0*temp(i)*ev2erg/m(i))
    efcolf(i)=frecol_base*Z(i)**2*lambda(i)*dens(i)*velrat(i)/v0
  enddo

end subroutine collis_init
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine lambda_alpha_beta(z1, z2, m1, m2, T1, T2, n1, n2, lambda_ab)

  use constants, only: ame,amp

  real(dp), intent(in) :: z1, z2, m1, m2, T1, T2, n1, n2
  real(dp), intent(out) :: lambda_ab
  real(dp) :: ne, ni, zi, Te, Ti, mi
  integer :: species1, species2

  species1 = sign(1,int(z1))
  species2 = sign(1,int(z2))

  if ((species1.eq.1).and.(species2.eq.1)) then
    lambda_ab = 23.d0-log(max(epsilon(1.d0), z1*z2*(m1+m2)  /  (m1*T2+m2*T1) * sqrt(n1*z1**2/T1 + n2*z2**2/T2)))
  elseif ((species1.eq.-1).and.(species2.eq.-1)) then !electron-electron (sign() gives -1 for electrons, never 2)
    lambda_ab = 23.5d0 - log(max(epsilon(1.d0), sqrt(n2)*T2**(-5.d0/4.d0))) - sqrt(1.d-5 + (log(T2)-2.d0)**2/16.d0)
  else
    if (species1.eq.1) then
      ne = n2
      ni = n1
      zi = z1
      Te = T2
      Ti = T1
      mi = m1
    else
      ne = n1
      ni = n2
      zi = z2
      Te = T1
      Ti = T2
      mi = m2
    endif
    if (Te.lt.Ti*ame/(mi)) then
      lambda_ab = 16.d0-log(max(epsilon(1.d0), sqrt(ni)*Ti**(-1.5d0)*zi**2*mi/amp))
    elseif (Te.lt.10*zi**2) then
      lambda_ab = 23.d0-log(max(epsilon(1.d0), sqrt(ne)*zi*Te**(-1.5d0)))
    else
      lambda_ab = 24.d0-log(max(epsilon(1.d0), sqrt(ne)/Te))
    endif
  endif

end subroutine lambda_alpha_beta
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
function collision_step(dhh,p,tau) result(dtau)
!  Step of stost (modes 1-4) in units of the free path: pitch-angle change of about epsilon per
!  step from the total (summed over species) pitch-angle diffusion coefficient dhh, longer for
!  slow particles (p < q), at most tau and upper_limit.
  real(dp), intent(in) :: dhh,p,tau
  real(dp) :: dtau
  real(dp), parameter :: epsilon = 0.1, q = 0.3, upper_limit = 30 !default-real literals as in the original stost (bitwise)

  dtau = min(epsilon**2/(2*dhh),tau,upper_limit)
  if (p.lt.q) then
    dtau = min(dtau*(q/p)**2,tau,upper_limit)
  endif
end function collision_step
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine stost(efcolf,velrat,enrat,z,dtau,iswmode,ierr,tau,randnum,nu_override,ou_maxwell)
!
!  z(1:5)   - phase space coordinates: z(1:3) - spatial position,
!                                      z(4)   - normalized velocity module
!                                      z(5)   - pitch parameter
!  dtau     - normalized time step: dtau=dtau*v0 - has the dimension of length
!  iswmode  - switch of the collision mode:
!               1 - full operator (pitch-angle and energy scattering and drag)
!               2 - energy scattering and drag only
!               3 - drag only
!               4 - pitch-angle scattering only
!               5 - Euler-Maruyama OU step on v_par (v_perp unchanged)
!  ierr     - error code:
!               0 - good,
!               1 - bad argument (pitch |z(5)| > 1 ),
!               2 - step over pitch exceeds 1 (pitch was
!                   replaced by randomly distributed on [-1,1]),
!               3 - new pitch module exceeds 1, reflection from
!                   the boundary was performed,
!               10 or >10 - new momentum module is less then
!                   prescribed minimum, reflection was performed.
!
  integer :: iswmode,ierr,n
  real(dp), parameter :: pmin=5.e-2
  real(dp) :: dtau,p,dpp,dhh,fpeff,alam,dalam,coala, upper_limit
  real(dp), dimension(5) :: z
  real(dp) :: ur, epsilon
  real(dp), dimension(:), intent(in) :: efcolf,velrat,enrat
  real(dp), dimension(size(efcolf)) :: dpp_vec,dhh_vec,fpeff_vec
  real(dp), optional :: tau
  real(dp), dimension(3), intent(in), optional :: randnum
  ! Optional caller-supplied override for the OU step rate, in code units
  ! (1/length). When present, iswmode=5 uses nu_step = nu_override * nu_scale_factor
  ! instead of nu_step = 4*dhh. Used to drive the OU operator with an external
  ! collision frequency table (e.g. KIM's nue.dat splined as nu_e(s)).
  real(dp), optional, intent(in) :: nu_override
  ! Optional, iswmode=5 with the velocity-dependent rate 4*dhh(p) only (Euler-Maruyama
  ! branch, no nu_override). The plain step evaluates drift and noise at the start
  ! point (Ito), whose steady state is f_M/nu(p), not the Maxwellian f_M. With
  ! ou_maxwell = .true. the noise amplitude is taken at the predicted end point
  ! (Haenggi-Klimontovich rule). This adds the drift sigma^2 dnu/dv_par, i.e. the
  ! operator d/dv_par[nu sigma^2 f_M d/dv_par(f/f_M)], which keeps f_M stationary.
  ! The rate is frozen below the speed ou_p_floor*sqrt(T/m) (module variable).
  logical, optional, intent(in) :: ou_maxwell
  real(dp) :: z4_save

  epsilon = 0.1
  upper_limit = 30
  n = size(efcolf)

  p=z(4)
  call coleff(efcolf,velrat,enrat,p,dpp_vec,dhh_vec,fpeff_vec)

  dpp   = sum(dpp_vec)   * nu_scale_factor
  dhh   = sum(dhh_vec)   * nu_scale_factor
  fpeff = sum(fpeff_vec) * nu_scale_factor

  ierr=0

  if (present(tau)) dtau = collision_step(dhh,z(4),tau)

  ! iswmode = 5: Euler-Maruyama Ornstein-Uhlenbeck step on the parallel
  ! velocity only.  v_perp_norm = z(4)*sqrt(1-z(5)^2) stays untouched.
  ! See docs/plans/2026-05-15-ou-collision-operator-euler-design.md.
  !
  ! Collision frequency: NRL perpendicular velocity-velocity diffusion rate
  !   ν_⊥(v) = 2 ν_0(v) [ (1 − 1/(2x))·ψ(x) + ψ'(x) ],  x = v²/v_T,β²
  ! Using onseff's dh(y) = NRL_bracket(y²)/y with y = xbeta = p·velrat, and
  ! efcolf(i) = (1/2)·ν_0,i(v0)·velrat(i)/v0 from collis_init, the per-species
  ! contribution simplifies to 4·v0·dh·efcolf/p² = 4·v0·dhh_vec(i), so in
  ! code units (rate / v0) the total is 4·dhh.  This is 2× the Lorentz
  ! deflection rate ν_D = 2·dhh because ν_⊥ = 2·ν_D when measured as
  ! d⟨v_⊥²⟩/dt / v² (the ℓ=2 Legendre mode of cos²θ decays at 3ν_D,
  ! contributing 2ν_D to sin²θ).
  ! dhh depends on the marker speed, hence on v_par.  A v_par-dependent rate
  ! or step length breaks the Gaussian invariant law of the OU process: with
  ! dtau = ou_nu_dtau/nu(v) the time spent per collision step grows with
  ! speed and a Maxwellian heats up.  The rate and the step are therefore
  ! evaluated at the background thermal speed p_th = sqrt(2 sigma_eq2), so
  ! they depend on position (density, temperature) only.
  if (iswmode.eq.5) then
    block
      real(dp) :: vpar_norm, vperp_norm, nu_step, sigma_eq2, xi_ou, nu_noise, p_pred, p_floor
      logical  :: use_maxwell
      real(dp) :: u_bm(2), decay_ou
      integer  :: i_bg
      i_bg = n
      vpar_norm  = z(4) * z(5)
      vperp_norm = z(4) * sqrt(max(0.0_dp, 1.0_dp - z(5)*z(5)))
      if (enrat(i_bg) .gt. 0.0_dp) then
        sigma_eq2 = 0.5_dp / enrat(i_bg)
      else
        sigma_eq2 = 0.5_dp
      end if
      use_maxwell = .false.
      if (present(ou_maxwell)) use_maxwell = ou_maxwell .and. .not. present(nu_override)
      if (present(nu_override)) then
        ! Caller provides nu in code units (1/length); apply the same
        ! nu_scale_factor that dhh-derived rates get above.
        nu_step  = nu_override * nu_scale_factor
      else if (use_maxwell) then
        ! Opt-in speed-dependent rate 4*dhh(p), frozen below ou_p_floor*sqrt(T/m); the
        ! noise below is taken at the predicted end point so that f_M stays stationary.
        nu_step = 4.0_dp * dhh
        p_floor = ou_p_floor * sqrt(sigma_eq2)
        if (z(4) .lt. p_floor) then
          call coleff(efcolf,velrat,enrat,p_floor,dpp_vec,dhh_vec,fpeff_vec)
          nu_step = 4.0_dp * sum(dhh_vec) * nu_scale_factor
        end if
      else
        call coleff(efcolf,velrat,enrat,sqrt(2.0_dp*sigma_eq2), &
                    dpp_vec,dhh_vec,fpeff_vec)
        nu_step  = 4.0_dp * sum(dhh_vec) * nu_scale_factor
      end if
      if (nu_step .le. 0.0_dp) return
      if (use_maxwell) then
        if (present(tau)) dtau = min(dtau, ou_maxwell_nudt / nu_step)
      else
        ! Euler-Maruyama step length from the same speed-independent rate
        ! (nu dtau = 2 epsilon^2, as epsilon^2/(2 dhh) for the Coulomb modes).
        if (present(tau)) dtau = min(2.0_dp*epsilon**2/nu_step, tau, upper_limit)
      end if
      if (ou_nu_dtau .gt. 0.0_dp) then
        ! Exact OU transition over dtau = ou_nu_dtau/nu (Box-Muller normal).
        ! Not capped by upper_limit (30 code units = 23 ns for thermal AUG
        ! electrons), which would force nu*dtau ~ 0.01 again.
        if (present(tau)) dtau = min(ou_nu_dtau / nu_step, tau)
        call random_number(u_bm)
        u_bm(1) = max(u_bm(1), tiny(1.0_dp))
        xi_ou = sqrt(-2.0_dp * log(u_bm(1))) * cos(2.0_dp * acos(-1.0_dp) * u_bm(2))
        call exact_ou_velocity(vpar_norm, sigma_eq2, nu_step * dtau, xi_ou)
      else
        if (present(randnum)) then
          ur = randnum(3)
        else
          call getran(0, ur)
        end if
        xi_ou     = dble(ur)
        nu_noise  = nu_step
        if (use_maxwell) then
          p_pred = max(p_floor, sqrt((vpar_norm + sqrt(2.0_dp * nu_step * sigma_eq2 * dtau) * xi_ou)**2 &
                                     + vperp_norm*vperp_norm))
          call coleff(efcolf,velrat,enrat,p_pred,dpp_vec,dhh_vec,fpeff_vec)
          nu_noise = 4.0_dp * sum(dhh_vec) * nu_scale_factor
        end if
        vpar_norm = vpar_norm &
                  + sqrt(2.0_dp * nu_noise * sigma_eq2 * dtau) * xi_ou &
                  - vpar_norm * nu_step * dtau
      end if
      z(4) = sqrt(vpar_norm*vpar_norm + vperp_norm*vperp_norm)
      ! OU evolves v_parallel alone. A speed floor would also change v_perp
      ! and destroy the Gaussian invariant distribution of this transition.
      if (z(4) > 0.0_dp) then
        z(5) = vpar_norm / z(4)
      else
        z(5) = 0.0_dp
      end if
    end block
    return
  end if

  if(iswmode.eq.1.or.iswmode.eq.4) then
    alam=z(5)
    coala=1.d0-alam**2

    if(coala.lt.0.d0) then
      ierr=1
      return
    endif

    if (present(randnum)) ur = randnum(1)
    if (.not.present(randnum)) call getran(1,ur)

    dalam=sqrt(2.d0*dhh*coala*dtau)*dble(ur)-2.d0*alam*dhh*dtau

    if(abs(dalam).gt.1.d0) then
      ierr=2
      if (present(randnum)) ur = randnum(2)
      if (.not.present(randnum)) call random_number(ur)

      alam=2.d0*(dble(ur)-0.5d0)
    else
      alam=alam+dalam
      if(alam.gt.1.d0) then
        ierr=3
        alam=2.d0-alam
      elseif(alam.lt.-1.d0) then
        ierr=3
        alam=-2.d0-alam
      endif
    endif

    z(5)=alam
    if(iswmode.eq.4) return
  endif

  if(iswmode.lt.3) then

    if (present(randnum)) ur = randnum(3)
    if (.not.present(randnum)) call getran(0,ur)

    z4_save = z(4)
    z(4)=z(4)+sqrt(abs(2.d0*dpp*dtau))*dble(ur)+fpeff*dtau
    if (z(4)/z4_save.gt.10) then
        print*, 'v_old/v0 = ', z4_save, 'v_new/v0 = ', z(4), 'ratio =', z(4)/z4_save  !, 'v_old = ', z4_save*3.508831372d9
    endif
  else
    z(4)=z(4)+fpeff*dtau
  endif

  if(z(4).lt.pmin) then
    ierr=ierr+10
    z(4)=pmin+abs(pmin-z(4))
  endif

  return
end subroutine stost
!
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine getran(irand,ur)

  ! Produces a random number with zero average and unit variance

  ! Input parameters: irand - 0 for continuous, 1 for +1 -1,
  ! Output parameters: ur   - random number

    integer :: irand
    real(dp) :: ur

    call random_number(ur)

    if(irand.eq.0) then !continuous random number, constant is sqrt(12)
      ur=3.464102*(ur-.5)
    else !discrete random number
      if(ur.gt..5) then
        ur=1.
      else
        ur=-1.
      endif
    endif

end subroutine getran
!
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
end module collis_ions