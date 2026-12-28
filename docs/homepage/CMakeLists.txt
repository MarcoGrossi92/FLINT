# The program that computes the Jacobian shown on the documentation's homepage, built against an installed FLINT:
# see update_data.py
cmake_minimum_required(VERSION 3.23)
project(flint_homepage LANGUAGES Fortran)
if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(FLINT 2.1 CONFIG REQUIRED)
add_executable(jacobian jacobian.f90)
target_link_libraries(jacobian PRIVATE FLINT::FLINT)
