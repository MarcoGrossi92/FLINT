# The installed package: cmake --install <build> --prefix <prefix>, then find_package(FLINT CONFIG REQUIRED)
#
#   <prefix>/lib/libFLINT.a              the library, FLINT::FLINT
#   <prefix>/lib/FLINT/                  what it was built with: libORION.a, libOSLO.a (FLINT::ORION, FLINT::OSLO) and,
#                                        when enabled, the installations of SUNDIALS and TecIO, and Cantera
#   <prefix>/include/flint/              the module files of FLINT, ORION and OSLO
#   <prefix>/lib/cmake/FLINT/            the CMake package
#
# ORION and OSLO have no package of their own, and FLINT's module files depend on theirs: the package carries the
# releases that FLINT was compiled with. Its files refer to each other by relative paths, so the folder can be moved;
# BLAS and LAPACK are the libraries of the machine, by the paths that the configure found.
include(CMakePackageConfigHelpers)

set(FLINT_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/FLINT")
set(FLINT_INSTALL_DEPDIR   "${CMAKE_INSTALL_LIBDIR}/FLINT")
set(FLINT_INSTALL_MODDIR   "${CMAKE_INSTALL_INCLUDEDIR}/flint")

# -------- Libraries and module files --------
install(TARGETS FLINT EXPORT FLINTTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        INCLUDES DESTINATION ${FLINT_INSTALL_MODDIR})
install(TARGETS ORION OSLO EXPORT FLINTTargets
        ARCHIVE DESTINATION ${FLINT_INSTALL_DEPDIR} LIBRARY DESTINATION ${FLINT_INSTALL_DEPDIR}
        INCLUDES DESTINATION ${FLINT_INSTALL_MODDIR})
install(DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}/" DESTINATION ${FLINT_INSTALL_MODDIR}
        FILES_MATCHING PATTERN "*.mod" PATTERN "*.smod")

# With Intel's -ipo the objects of the libraries hold IR, which only a link with -ipo reads
string(TOUPPER "${CMAKE_BUILD_TYPE}" _flint_config)
if ("${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${_flint_config}}" MATCHES "(^| )-ipo( |$)")
  target_link_options(FLINT INTERFACE $<INSTALL_INTERFACE:-ipo>)
endif()

# -------- SUNDIALS, TecIO and Cantera --------
# SUNDIALS and TecIO are installations, copied whole with their CMake packages
if (USE_SUNDIALS)
  get_target_property(_flint_sundials OSLO OSLO_SUNDIALS_DIR)
  if (NOT _flint_sundials)
    # OSLO older than the property: the folder it uses by default
    get_target_property(_flint_oslo OSLO SOURCE_DIR)
    set(_flint_sundials "${_flint_oslo}/sundials-install")
  endif()
  install(DIRECTORY "${_flint_sundials}/" DESTINATION ${FLINT_INSTALL_DEPDIR}/sundials)
endif()

set(FLINT_TECIO "")
if (USE_TECIO)
  set(FLINT_TECIO tecio)
  if (USE_MPI)
    set(FLINT_TECIO teciompi)
  endif()
  # find_package of ORION left <installation>/lib/cmake/<name> in the cache
  get_filename_component(_flint_tecio "${${FLINT_TECIO}_DIR}/../../.." ABSOLUTE)
  # without its headers: FLINT uses it through ORION
  install(DIRECTORY "${_flint_tecio}/" DESTINATION ${FLINT_INSTALL_DEPDIR}/tecio PATTERN "include" EXCLUDE)
endif()

if (USE_CANTERA)
  install(TARGETS FLINT_Cantera EXPORT FLINTTargets)
  install(FILES "${canteraD}/build/lib/libcantera_fortran.a" "${canteraD}/build/lib/libcantera.a"
          DESTINATION ${FLINT_INSTALL_DEPDIR}/cantera/lib)
  install(DIRECTORY "${canteraD}/build/src/fortran/" DESTINATION ${FLINT_INSTALL_DEPDIR}/cantera/include
          FILES_MATCHING PATTERN "*.mod")
  # a program that uses rhs_cantera uses Cantera's modules too
  target_include_directories(FLINT INTERFACE $<INSTALL_INTERFACE:${FLINT_INSTALL_DEPDIR}/cantera/include>)
endif()

# -------- CMake package --------
foreach(_opt USE_SUNDIALS USE_TECIO USE_CANTERA USE_OPENMP USE_MPI)
  set(FLINT_${_opt} OFF)
  if (${_opt})
    set(FLINT_${_opt} ON)
  endif()
endforeach()
foreach(_dep ORION OSLO)
  get_property(FLINT_${_dep}_VERSION GLOBAL PROPERTY SEMVER_${_dep}_VERSION)
endforeach()
configure_package_config_file("${CMAKE_CURRENT_LIST_DIR}/FLINTConfig.cmake.in" "${PROJECT_BINARY_DIR}/FLINTConfig.cmake"
                              INSTALL_DESTINATION ${FLINT_INSTALL_CMAKEDIR} PATH_VARS FLINT_INSTALL_DEPDIR)
# as SemVerDeps: a request for 2.1 accepts 2.1.0 and later 2.x
write_basic_package_version_file("${PROJECT_BINARY_DIR}/FLINTConfigVersion.cmake" COMPATIBILITY SameMajorVersion)
install(FILES "${PROJECT_BINARY_DIR}/FLINTConfig.cmake" "${PROJECT_BINARY_DIR}/FLINTConfigVersion.cmake"
        DESTINATION ${FLINT_INSTALL_CMAKEDIR})
install(EXPORT FLINTTargets NAMESPACE FLINT:: DESTINATION ${FLINT_INSTALL_CMAKEDIR})
install(FILES "${PROJECT_SOURCE_DIR}/LICENSE.txt" DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/FLINT)
