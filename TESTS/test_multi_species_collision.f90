program test_multi_species_collision

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use collis_ions, only: collis_init, onseff
    use constants, only: amp, ame, ev2erg
    use utils_parallelised_particle_pushing_mod, only: update_background_reservoir

    implicit none

    logical :: all_passed

    all_passed = .true.
    call test_two_species(all_passed)
    call test_five_species(all_passed)
    call test_background_reservoir(all_passed)
    call test_onseff_small_argument(all_passed)

    if (.not. all_passed) then
        print *, 'FAIL: some tests failed'
        error stop 1
    end if
    print *, 'PASS: all multi-species collision tests passed'

contains

subroutine test_onseff_small_argument(all_passed)

    ! Just above the series branch the closed form of dp cancels strongly. Compare with the
    ! Taylor series dp = (2/sqrt(pi)) sum_n>=1 (-1)^(n+1) 2n v^(2n-2) / (n! (2n+1)).
    logical, intent(inout) :: all_passed

    real(dp), parameter :: sqrt_pi = 1.7724538509055160273_dp
    real(dp), parameter :: speeds(4) = (/0.0101_dp, 0.0189_dp, 0.05_dp, 0.2_dp/)
    real(dp) :: v, dp_code, dh_code, dpd_code, series, term
    integer :: i, n

    print *, '--- onseff against its Taylor series ---'
    do i = 1, size(speeds)
        v = speeds(i)
        series = 0.0_dp
        term = 1.0_dp
        do n = 1, 30
            term = term / real(n, dp)
            series = series + (-1)**(n + 1) * 2 * n * term * v**(2 * n - 2) / real(2 * n + 1, dp)
        end do
        series = 2.0_dp / sqrt_pi * series
        call onseff(v, dp_code, dh_code, dpd_code)
        print *, '  v = ', v, ' dp relative error = ', dp_code / series - 1.0_dp
        if (abs(dp_code / series - 1.0_dp) > 1.0e-10_dp) then
            print *, 'FAIL: onseff dp off its Taylor series at v = ', v
            all_passed = .false.
        end if
    end do

end subroutine test_onseff_small_argument

subroutine test_two_species(all_passed)

    logical, intent(inout) :: all_passed

    integer, parameter :: n = 2
    real(dp) :: m1, z1, e0, v0
    real(dp), dimension(n) :: masses, charges, densities, temperatures
    real(dp), dimension(n) :: efcolf, velrat, enrat
    integer :: i

    m1 = 2.0_dp * amp
    z1 = 1.0_dp
    e0 = 3500.0_dp

    masses = (/2.0_dp * amp, ame/)
    charges = (/1.0_dp, -1.0_dp/)
    densities = (/3.0d13, 3.0d13/)
    temperatures = (/3500.0_dp, 3500.0_dp/)

    call collis_init(m1, z1, masses, charges, densities, temperatures, &
                     e0, v0, efcolf, velrat, enrat)

    print *, '--- 2-species test (D+ and e-) ---'
    print *, '  v0 = ', v0
    do i = 1, n
        print *, '  efcolf(', i, ') = ', efcolf(i)
    end do

    do i = 1, n
        if (efcolf(i) <= 0.0_dp) then
            print *, 'FAIL: efcolf(', i, ') <= 0 in 2-species test'
            all_passed = .false.
        end if
    end do

    if (v0 <= 0.0_dp) then
        print *, 'FAIL: v0 <= 0 in 2-species test'
        all_passed = .false.
    end if

end subroutine test_two_species

subroutine test_five_species(all_passed)

    logical, intent(inout) :: all_passed

    integer, parameter :: n2 = 2
    integer, parameter :: n5 = 5
    real(dp) :: m1, z1, e0, v0_2, v0_5
    real(dp), dimension(n2) :: masses_2, charges_2, densities_2, temperatures_2
    real(dp), dimension(n2) :: efcolf_2, velrat_2, enrat_2
    real(dp), dimension(n5) :: masses_5, charges_5, densities_5, temperatures_5
    real(dp), dimension(n5) :: efcolf_5, velrat_5, enrat_5
    real(dp) :: total_freq_2, total_freq_5
    real(dp) :: ne10_z2n
    integer :: i
    integer :: max_impurity_idx
    real(dp) :: max_impurity_z2n

    m1 = 2.0_dp * amp
    z1 = 1.0_dp
    e0 = 3500.0_dp

    masses_2 = (/2.0_dp * amp, ame/)
    charges_2 = (/1.0_dp, -1.0_dp/)
    densities_2 = (/3.0d13, 3.0d13/)
    temperatures_2 = (/3500.0_dp, 3500.0_dp/)

    call collis_init(m1, z1, masses_2, charges_2, densities_2, &
                     temperatures_2, e0, v0_2, efcolf_2, velrat_2, enrat_2)

    total_freq_2 = sum(efcolf_2)

    ! 5-species: e-, D+, Ne10+, Ne9+, Ne8+
    ! Neon mass ~ 20 amu
    masses_5(1) = 2.0_dp * amp       ! D+
    masses_5(2) = 20.0_dp * amp      ! Ne10+
    masses_5(3) = 20.0_dp * amp      ! Ne9+
    masses_5(4) = 20.0_dp * amp      ! Ne8+
    masses_5(5) = ame                 ! e-

    charges_5(1) = 1.0_dp            ! D+
    charges_5(2) = 10.0_dp           ! Ne10+
    charges_5(3) = 9.0_dp            ! Ne9+
    charges_5(4) = 8.0_dp            ! Ne8+
    charges_5(5) = -1.0_dp           ! e-

    densities_5(1) = 2.0d13          ! D+
    densities_5(2) = 1.0d12          ! Ne10+
    densities_5(3) = 5.0d11          ! Ne9+
    densities_5(4) = 3.0d11          ! Ne8+
    densities_5(5) = 3.88d13         ! e- (quasi-neutrality)

    temperatures_5 = 3500.0_dp

    call collis_init(m1, z1, masses_5, charges_5, densities_5, &
                     temperatures_5, e0, v0_5, efcolf_5, velrat_5, enrat_5)

    total_freq_5 = sum(efcolf_5)

    print *, ''
    print *, '--- 5-species test (D+, Ne10+, Ne9+, Ne8+, e-) ---'
    print *, '  v0 = ', v0_5
    do i = 1, n5
        print *, '  efcolf(', i, ') = ', efcolf_5(i)
    end do
    print *, '  total_freq_2 = ', total_freq_2
    print *, '  total_freq_5 = ', total_freq_5

    ! All efcolf must be positive
    do i = 1, n5
        if (efcolf_5(i) <= 0.0_dp) then
            print *, 'FAIL: efcolf(', i, ') <= 0 in 5-species test'
            all_passed = .false.
        end if
    end do

    ! Total collision frequency must be higher with impurities
    if (total_freq_5 <= total_freq_2) then
        print *, 'FAIL: 5-species total freq should exceed 2-species'
        print *, '  total_freq_5 = ', total_freq_5
        print *, '  total_freq_2 = ', total_freq_2
        all_passed = .false.
    end if

    ! Ne10+ (index 2) should have the highest Z^2*n among impurities
    ! (indices 2, 3, 4)
    ne10_z2n = charges_5(2)**2 * densities_5(2)
    max_impurity_idx = 2
    max_impurity_z2n = ne10_z2n
    do i = 3, 4
        if (charges_5(i)**2 * densities_5(i) > max_impurity_z2n) then
            max_impurity_z2n = charges_5(i)**2 * densities_5(i)
            max_impurity_idx = i
        end if
    end do

    if (max_impurity_idx /= 2) then
        print *, 'FAIL: Ne10+ should dominate impurity Z^2*n'
        all_passed = .false.
    end if

    ! Ne10+ collision frequency should be highest among impurities
    ! (efcolf scales with Z^2*n for similar masses/temperatures)
    if (efcolf_5(2) <= efcolf_5(3) .or. efcolf_5(2) <= efcolf_5(4)) then
        print *, 'FAIL: Ne10+ efcolf should dominate among impurities'
        all_passed = .false.
    end if

end subroutine test_five_species

subroutine test_background_reservoir(all_passed)
    ! Alpha marker with a signed (delta-f) weight on a deuterium background:
    ! r*m_t*dv + d(m_b*u_b) = 0 and r*dE + d(m_b*u_b**2/2 + 3/2*T_b) = 0.

    logical, intent(inout) :: all_passed

    real(dp), parameter :: m_t = 4.0_dp*amp, m_b = 2.0_dp*amp, r = -0.3_dp
    real(dp), parameter :: dv = 2.0e7_dp, de = 5.0e-9_dp, u0 = 1.0e6_dp, t0 = 1.0e3_dp
    real(dp) :: u_b, temp_b

    u_b = u0
    temp_b = t0
    call update_background_reservoir(m_t, m_b, r, dv, de, u_b, temp_b)

    if (abs(r*m_t*dv + m_b*(u_b - u0)) > 1.0e-12_dp*m_b*abs(u_b)) then
        print *, 'FAIL: background reservoir does not conserve momentum'
        all_passed = .false.
    end if
    if (abs(r*de + m_b*(u_b**2 - u0**2)/2 + 1.5_dp*(temp_b - t0)*ev2erg) > 1.0e-12_dp*abs(de)) then
        print *, 'FAIL: background reservoir does not conserve energy'
        all_passed = .false.
    end if

    ! Guard: an exchange that would drive the background temperature
    ! non-positive is rejected, keeping the previous reservoir state.
    u_b = u0
    temp_b = t0
    call update_background_reservoir(m_t, m_b, 1.0e5_dp, 0.0_dp, 1.0e-2_dp, u_b, temp_b)
    if (temp_b /= t0 .or. u_b /= u0) then
        print *, 'FAIL: background reservoir guard did not reject a non-positive temperature'
        all_passed = .false.
    end if

end subroutine test_background_reservoir

end program test_multi_species_collision
