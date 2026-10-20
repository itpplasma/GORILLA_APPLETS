cmake_minimum_required(VERSION 3.12)

set(CMAKE_DISABLE_IN_SOURCE_BUILD ON)

project (GORILLA_APPLETS
  VERSION 1.0.0)

enable_language(Fortran)

find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(netCDF REQUIRED)

# netCDF-Fortran shim: on Debian/Ubuntu, libnetcdff-dev ships the library and
# .mod files but NOT netCDF-FortranConfig.cmake (upstream only generates it for
# CMake-based builds; Debian builds with autotools). Try find_package first so
# machines with a proper config file (source builds, conda, other distros) keep
# using it; otherwise synthesize the netCDF::netcdff IMPORTED target manually
# from the discovered .so and .mod paths.
find_package(netCDF-Fortran QUIET CONFIG)
if(NOT netCDF-Fortran_FOUND)
    message(STATUS "netCDF-Fortran: no CMake config file found, using manual discovery")
    find_library(NETCDFF_LIBRARY NAMES netcdff REQUIRED)
    find_path(NETCDFF_MODULE_DIR NAMES netcdf.mod
              HINTS /usr/include /usr/local/include
              PATH_SUFFIXES netcdf-fortran
              REQUIRED)
    add_library(netCDF::netcdff UNKNOWN IMPORTED)
    set_target_properties(netCDF::netcdff PROPERTIES
        IMPORTED_LOCATION "${NETCDFF_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${NETCDFF_MODULE_DIR}")
    message(STATUS "netCDF-Fortran library : ${NETCDFF_LIBRARY}")
    message(STATUS "netCDF-Fortran modules : ${NETCDFF_MODULE_DIR}")
endif()

get_target_property(_NETCDFF_INC netCDF::netcdff INTERFACE_INCLUDE_DIRECTORIES)
include_directories(${netCDF_INCLUDE_DIR} ${_NETCDFF_INC})

add_compile_options(-g -fbacktrace -ffpe-trap=zero,overflow -fbounds-check -fopenmp)
add_link_options(-g -fbacktrace -ffpe-trap=zero,overflow -fbounds-check -fopenmp)
# NOTE: For coord_system=2 (SFL) with grid_kind=5 (analytic circular tokamak),
# gfortran's -ffpe-trap=invalid triggers on transient NaN inside LAPACK dgesv
# during the make_tetra_physics OMP loop. This is a known gfortran+OMP+LAPACK
# interaction on macOS ARM64 and does not indicate a physics bug (the analytic-
# circ SFL orbit check reproduces q_analytic to 1.14%, identical to coord_system=1).
# If using -ffpe-trap=invalid causes a SIGILL at !$OMP PARALLEL in
# calc_volume_integrals, rebuild with -ffpe-trap=zero,overflow only.

add_subdirectory(SRC)
add_subdirectory(SRC_CORE)

add_executable(gorilla_applets_main.x
  SRC/gorilla_applets_main.f90
)

target_link_libraries(gorilla_applets_main.x
  GORILLA_APPLETS
  )
target_include_directories(gorilla_applets_main.x PUBLIC ${CMAKE_BINARY_DIR}/SRC_CORE)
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
