# The CTest test package/find_package (src/test/CMakeLists.txt): the installed package, used as an independent project
# uses it. cmake -DBUILD_DIR= -DCONFIG= -DSOURCE_DIR= -DWORK_DIR= -DFC= -DGENERATOR= -P test-find_package.cmake
function(run)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE result)
  if (NOT result EQUAL 0)
    list(JOIN ARGN " " command)
    message(FATAL_ERROR "[FAIL] ${command}")
  endif()
endfunction()

file(REMOVE_RECURSE "${WORK_DIR}")
run(${CMAKE_COMMAND} --install "${BUILD_DIR}" --config "${CONFIG}" --prefix "${WORK_DIR}/first")
# The package has no path of the folder where it was installed, nor of the build: it works from another one
file(RENAME "${WORK_DIR}/first" "${WORK_DIR}/prefix")
file(GLOB_RECURSE package_files "${WORK_DIR}/prefix/*/cmake/FLINT/*.cmake")
foreach(file IN LISTS package_files)
  file(READ "${file}" text)
  foreach(path "${WORK_DIR}/first" "${BUILD_DIR}")
    string(FIND "${text}" "${path}" position)
    if (NOT position EQUAL -1)
      message(FATAL_ERROR "[FAIL] ${file} refers to ${path}")
    endif()
  endforeach()
endforeach()

run(${CMAKE_COMMAND} -S "${SOURCE_DIR}" -B "${WORK_DIR}/build" -G "${GENERATOR}" "-DCMAKE_PREFIX_PATH=${WORK_DIR}/prefix"
    "-DCMAKE_Fortran_COMPILER=${FC}" -DCMAKE_BUILD_TYPE=Release)
run(${CMAKE_COMMAND} --build "${WORK_DIR}/build" --config Release)
get_filename_component(bin "${CMAKE_COMMAND}" DIRECTORY)
run("${bin}/ctest" --test-dir "${WORK_DIR}/build" -C Release --verbose)
message(STATUS "[PASS] find_package(FLINT)")
