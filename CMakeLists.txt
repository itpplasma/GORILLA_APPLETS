cmake_minimum_required(VERSION 3.12)

set(CMAKE_DISABLE_IN_SOURCE_BUILD ON)

project (GORILLA_APPLETS
  VERSION 1.0.0)

enable_language(Fortran)

if(UNIX AND NOT APPLE)
  include_directories(/usr/include)
elseif(APPLE)
  # Locate netCDF via nf-config / nc-config so the build works with either
  # Homebrew or MacPorts instead of assuming a fixed prefix. netCDF-Fortran
  # (libnetcdff, the .mod) and netCDF-C (libnetcdf) live under different
  # prefixes on Homebrew, so query both. Fall back to the common prefixes
  # when the config tools are not on PATH.
  find_program(NF_CONFIG nf-config)
  find_program(NC_CONFIG nc-config)
  if(NF_CONFIG)
    execute_process(COMMAND ${NF_CONFIG} --includedir
                    OUTPUT_VARIABLE NETCDF_FORTRAN_INCLUDEDIR
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    execute_process(COMMAND ${NF_CONFIG} --prefix
                    OUTPUT_VARIABLE NETCDF_FORTRAN_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    include_directories(${NETCDF_FORTRAN_INCLUDEDIR})
    link_directories(${NETCDF_FORTRAN_PREFIX}/lib)
  endif()
  if(NC_CONFIG)
    execute_process(COMMAND ${NC_CONFIG} --includedir
                    OUTPUT_VARIABLE NETCDF_C_INCLUDEDIR
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    execute_process(COMMAND ${NC_CONFIG} --libdir
                    OUTPUT_VARIABLE NETCDF_C_LIBDIR
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    include_directories(${NETCDF_C_INCLUDEDIR})
    link_directories(${NETCDF_C_LIBDIR})
  endif()
  if(NOT NF_CONFIG AND NOT NC_CONFIG)
    if(CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64")
      include_directories(/opt/homebrew/include /opt/local/include)
      link_directories(/opt/homebrew/lib /opt/local/lib)
    elseif(CMAKE_SYSTEM_PROCESSOR STREQUAL "x86_64")
      include_directories(/usr/local/include)
      link_directories(/usr/local/lib)
    endif()
  endif()

  # Prefer Homebrew's OpenBLAS over Accelerate. On Intel Macs, Accelerate's
  # AVX-512 kernels (e.g. dtrsm inside dgesv) divide unused vector lanes,
  # which raises spurious SIGFPE under -ffpe-trap. OpenBLAS is keg-only, so
  # pass its prefix explicitly. Override with -DBLA_VENDOR=... if needed.
  if(NOT DEFINED BLA_VENDOR)
    execute_process(COMMAND brew --prefix openblas
                    OUTPUT_VARIABLE OPENBLAS_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
    if(OPENBLAS_PREFIX AND EXISTS "${OPENBLAS_PREFIX}/lib")
      list(APPEND CMAKE_PREFIX_PATH "${OPENBLAS_PREFIX}")
      set(BLA_VENDOR OpenBLAS)
    else()
      message(WARNING "OpenBLAS not found, falling back to Accelerate. "
                      "Accelerate may raise spurious SIGFPE under -ffpe-trap "
                      "(fix: brew install openblas).")
    endif()
  endif()
endif()

find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(netCDF REQUIRED)

# No -ffpe-trap=invalid: LAPACK dgesv produces transient NaN in the
# make_tetra_physics OMP loop for grid_kind=5 with coord_system=2 (macOS ARM64).
# Bounds checking costs runtime in the orbit loops; production runs may switch it off.
option(GORILLA_BOUNDS_CHECK "Compile with -fbounds-check" ON)
add_compile_options(-g -fbacktrace -ffpe-trap=zero,overflow -fopenmp -ffree-line-length-none)
add_link_options(-g -fbacktrace -ffpe-trap=zero,overflow -fopenmp)
if(GORILLA_BOUNDS_CHECK)
  add_compile_options(-fbounds-check)
  add_link_options(-fbounds-check)
endif()

enable_testing()

add_subdirectory(SRC)
add_subdirectory(SRC_CORE)
add_subdirectory(TESTS)

add_executable(gorilla_applets_main.x
  SRC/gorilla_applets_main.f90
)

target_link_libraries(gorilla_applets_main.x
  GORILLA_APPLETS
  )
target_include_directories(gorilla_applets_main.x PUBLIC ${CMAKE_BINARY_DIR}/SRC_CORE)
include(CTest)
if(BUILD_TESTING)
    add_executable(test_ou_collision_invariant.x
        SRC_CORE/constants_mod.f90
        SRC/collis_ions_mod.f90
        TESTS/test_ou_collision_invariant.f90)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ou_test_modules)
    set_target_properties(test_ou_collision_invariant.x PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/ou_test_modules)
    target_include_directories(test_ou_collision_invariant.x PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/ou_test_modules)
    add_test(NAME ou_collision_invariant COMMAND test_ou_collision_invariant.x)
    # Analytic moment oracle; no equilibrium or orbit calculation is required.
    add_executable(test_rmp_profile_moments.x
        SRC/rmp_response_currents/rmp_profile_moments_mod.f90
        TESTS/test_rmp_profile_moments.f90)
    set_target_properties(test_rmp_profile_moments.x PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/moment_test_modules)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/moment_test_modules)
    target_include_directories(test_rmp_profile_moments.x PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/moment_test_modules)
    add_test(NAME rmp_profile_moments COMMAND test_rmp_profile_moments.x)
endif()

if(BUILD_TESTING)
    add_executable(test_rmp_volume_loading.x
        SRC/rmp_response_currents/rmp_volume_loading_mod.f90
        TESTS/test_rmp_volume_loading.f90)
    set_target_properties(test_rmp_volume_loading.x PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/volume_test_modules)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/volume_test_modules)
    target_include_directories(test_rmp_volume_loading.x PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/volume_test_modules)
    add_test(NAME rmp_volume_loading COMMAND test_rmp_volume_loading.x)
endif()

if(BUILD_TESTING)
    add_executable(test_rmp_maxwellian_loading.x
        SRC/rmp_response_currents/rmp_maxwellian_loading_mod.f90
        TESTS/test_rmp_maxwellian_loading.f90)
    set_target_properties(test_rmp_maxwellian_loading.x PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/maxwellian_test_modules)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/maxwellian_test_modules)
    target_include_directories(test_rmp_maxwellian_loading.x PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/maxwellian_test_modules)
    add_test(NAME rmp_maxwellian_loading COMMAND test_rmp_maxwellian_loading.x)
endif()

if(BUILD_TESTING)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/potential_fixture)
    add_executable(test_rmp_equilibrium_potential.x
        TESTS/test_rmp_equilibrium_potential.f90)
    target_link_libraries(test_rmp_equilibrium_potential.x GORILLA_APPLETS)
    add_test(NAME rmp_equilibrium_potential COMMAND test_rmp_equilibrium_potential.x)
endif()

# Exact cylinder provider. It needs the characteristic backend, not a toroidal mesh.
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/cylindrical_modules")
add_executable(gorilla_cylindrical_response.x
    SRC/rmp_response_currents/cylindrical_electron_response_mod.f90
    SRC/rmp_response_currents/cylindrical_response_main.f90)
set_target_properties(gorilla_cylindrical_response.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/cylindrical_modules")
target_link_libraries(gorilla_cylindrical_response.x GORILLA ${LAPACK_LIBRARIES})

# Actual tetrahedral electron characteristics, with a cylindrical control variate.
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/orbit_modules")
add_executable(gorilla_orbit_response.x
    SRC/rmp_response_currents/cylindrical_electron_response_mod.f90
    SRC/rmp_response_currents/orbit_response_main.f90)
set_target_properties(gorilla_orbit_response.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/orbit_modules")
target_link_libraries(gorilla_orbit_response.x GORILLA_APPLETS ${LAPACK_LIBRARIES})

# Static gyrokinetic ions with full perpendicular-velocity Bessel quadrature.
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/ion_modules")
add_executable(gorilla_cylindrical_ion_response.x
    SRC/rmp_response_currents/cylindrical_electron_response_mod.f90
    SRC/rmp_response_currents/cylindrical_ion_response_mod.f90
    SRC/rmp_response_currents/cylindrical_ion_response_main.f90)
set_target_properties(gorilla_cylindrical_ion_response.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/ion_modules")
target_link_libraries(gorilla_cylindrical_ion_response.x GORILLA ${LAPACK_LIBRARIES})

file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/ion_orbit_modules")
add_executable(gorilla_orbit_ion_response.x
    SRC/rmp_response_currents/cylindrical_electron_response_mod.f90
    SRC/rmp_response_currents/cylindrical_ion_response_mod.f90
    SRC/rmp_response_currents/cylindrical_ion_mu_response_mod.f90
    SRC/rmp_response_currents/ion_reentry_rules_mod.f90
    SRC/rmp_response_currents/orbit_ion_response_main.f90)
set_target_properties(gorilla_orbit_ion_response.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/ion_orbit_modules")
target_link_libraries(gorilla_orbit_ion_response.x GORILLA_APPLETS ${LAPACK_LIBRARIES})

# Full-f test-particle ensemble across a static magnetic island (opt-in, gorilla-islands).
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/island_modules")
add_executable(gorilla_island_flattening.x SRC/islands/island_flattening_main.f90)
set_target_properties(gorilla_island_flattening.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/island_modules")
target_include_directories(gorilla_island_flattening.x PUBLIC ${CMAKE_BINARY_DIR}/SRC_CORE ${CMAKE_BINARY_DIR}/SRC)
target_link_libraries(gorilla_island_flattening.x GORILLA_APPLETS ${LAPACK_LIBRARIES})

# Deterministic frozen-cylinder diffused electron response (gorilla-islands, ion-resonance step 1).
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/diffcyl_modules")
add_executable(gorilla_diffused_cylinder_response.x
    SRC/rmp_response_currents/cylindrical_electron_response_mod.f90
    SRC/islands/diffused_cylinder_response_main.f90)
set_target_properties(gorilla_diffused_cylinder_response.x PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/diffcyl_modules")
target_link_libraries(gorilla_diffused_cylinder_response.x GORILLA ${LAPACK_LIBRARIES})
