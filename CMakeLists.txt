cmake_minimum_required(VERSION 3.24)
project(ora-f LANGUAGES Fortran)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CTest)
find_package(MPI REQUIRED COMPONENTS Fortran)

set(module_dir "${CMAKE_CURRENT_BINARY_DIR}/modules")
set(install_module_dir "${CMAKE_INSTALL_INCLUDEDIR}/ora-f")
set(package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/ora-f")
file(MAKE_DIRECTORY "${module_dir}")

add_library(ora-f src/ora.f90 src/ora_hash.f90 src/ora_sort.f90)
add_library(ora-f::ora-f ALIAS ora-f)
set_target_properties(ora-f PROPERTIES Fortran_MODULE_DIRECTORY "${module_dir}")
target_include_directories(ora-f PUBLIC
  "$<BUILD_INTERFACE:${module_dir}>"
  "$<INSTALL_INTERFACE:${install_module_dir}>")
target_link_libraries(ora-f PUBLIC MPI::MPI_Fortran)
set_source_files_properties(src/ora.f90 PROPERTIES Fortran_PREPROCESS ON)

option(ORA_NONTEMPORAL "ora_numeric: write contiguous copied rows with non-temporal stores (x86-64, needs a C compiler)" OFF)
if(ORA_NONTEMPORAL)
  enable_language(C)
  target_sources(ora-f PRIVATE src/ora_nontemporal.c)
  target_compile_definitions(ora-f PRIVATE ORA_NONTEMPORAL)
endif()

option(ORA_OPENMP "ora_symbolic and ora_numeric: split the owned rows over OpenMP threads" OFF)
if(ORA_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS Fortran)
  target_link_libraries(ora-f PUBLIC OpenMP::OpenMP_Fortran)
endif()

install(TARGETS ora-f EXPORT ora-f-targets)
install(FILES "${module_dir}/ora.mod" DESTINATION "${install_module_dir}")
install(EXPORT ora-f-targets NAMESPACE ora-f:: DESTINATION "${package_dir}")
configure_package_config_file(misc/ora-f-config.cmake.in ora-f-config.cmake INSTALL_DESTINATION "${package_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/ora-f-config.cmake" DESTINATION "${package_dir}")

if(BUILD_TESTING)
  add_executable(test_ora test/test_ora.f90)
  target_link_libraries(test_ora PRIVATE ora-f::ora-f)
  add_executable(bench_ora test/bench_ora.f90)
  target_link_libraries(bench_ora PRIVATE ora-f::ora-f)
  add_test(NAME ora
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 4 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:test_ora> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(ora PROPERTIES PROCESSORS 4 TIMEOUT 120)
endif()
