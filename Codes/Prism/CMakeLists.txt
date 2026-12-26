cmake_minimum_required(VERSION 3.20)
project(Prism LANGUAGES C CXX)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(PkgConfig REQUIRED)
pkg_check_modules(PRISM_FLINT REQUIRED IMPORTED_TARGET flint=3.6.0)
find_package(Threads REQUIRED)

option(PRISM_NATIVE "Optimize for the build CPU" OFF)
option(PRISM_SCALAR "Use the scalar digit kernel" OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  include(CTest)
  option(PRISM_EXAMPLES "Build the example program" ON)
else()
  option(PRISM_EXAMPLES "Build the example program" OFF)
endif()

add_library(prism STATIC
    core/src/prototype.cpp core/src/rows.cpp core/src/wordlift.cpp
    core/src/classical.cpp core/generated/dispatch.c
    core/large/kernel.cpp core/generated/largeinterface.cpp
    core/large/finite.cpp core/large/widelift.cpp core/large/fastrows.cpp
    core/large/digits.cpp core/large/structure.cpp core/large/api.cpp)
add_library(Prism::prism ALIAS prism)
target_compile_features(prism PUBLIC cxx_std_20 PRIVATE c_std_11)
set_target_properties(prism PROPERTIES CXX_EXTENSIONS OFF C_EXTENSIONS OFF POSITION_INDEPENDENT_CODE ON)
target_include_directories(prism
  PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
         "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
  PRIVATE core/include include/prism/detail core/large "${PRISM_FLINT_INCLUDEDIR}/flint")
target_link_libraries(prism PUBLIC PkgConfig::PRISM_FLINT Threads::Threads m)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(prism PRIVATE -fno-strict-aliasing)
  if(PRISM_NATIVE)
    target_compile_options(prism PRIVATE -march=native)
  endif()
endif()
if(PRISM_SCALAR)
  target_compile_definitions(prism PRIVATE SP_SCALAR_DIGITS=1)
endif()

if(PRISM_EXAMPLES)
  add_executable(prism-example examples/factor.cpp)
  target_link_libraries(prism-example PRIVATE Prism::prism)
endif()
if(BUILD_TESTING AND CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  add_executable(prism-check tests/check.cpp)
  target_link_libraries(prism-check PRIVATE Prism::prism)
  add_test(NAME exact_factorization COMMAND prism-check)
  if(PRISM_EXAMPLES)
    add_test(NAME example COMMAND prism-example)
  endif()
endif()

set(pkgdir "${CMAKE_INSTALL_LIBDIR}/cmake/Prism")
configure_package_config_file(cmake/PrismConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/PrismConfig.cmake" INSTALL_DESTINATION "${pkgdir}")
install(TARGETS prism EXPORT PrismTargets ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}")
install(DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT PrismTargets FILE PrismTargets.cmake NAMESPACE Prism:: DESTINATION "${pkgdir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/PrismConfig.cmake" DESTINATION "${pkgdir}")
install(FILES LICENSE NOTICE.md README.md SOURCE.txt DESTINATION "${CMAKE_INSTALL_DATADIR}/Prism")
install(DIRECTORY licenses/ DESTINATION "${CMAKE_INSTALL_DATADIR}/Prism/licenses")
