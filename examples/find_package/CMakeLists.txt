# A project of its own that uses an installed FLINT, found with find_package:
#
#   cmake -S . -B build -DCMAKE_PREFIX_PATH=<where FLINT is installed>
#   cmake --build build
#   ctest --test-dir build --output-on-failure
#
# The Fortran compiler must be the one that built FLINT.
cmake_minimum_required(VERSION 3.23)
project(flint_consumer LANGUAGES Fortran)

if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(FLINT 2.1 CONFIG REQUIRED)
message(STATUS "FLINT ${FLINT_VERSION}: ${FLINT_DIR}")

# The mechanisms are data, not part of the installed package: the folder of Westbrook-Dryer's in FLINT's repository
set(MECHANISM_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../database/WD" CACHE PATH "Folder of the WD mechanism")

enable_testing()
foreach(program properties chemistry)
  add_executable(${program} ${program}.f90)
  target_link_libraries(${program} PRIVATE FLINT::FLINT)
  add_test(NAME ${program} COMMAND ${program} "${MECHANISM_DIR}")
endforeach()
