cmake_minimum_required(VERSION 3.18)

project(back_pvt LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BACKPVT_BUILD_TESTS "Build command-line test executables" OFF)

set(ALEPHW_DIR "" CACHE PATH "Path to Aleph-w root directory")
if(NOT ALEPHW_DIR AND DEFINED ENV{ALEPHW})
  set(ALEPHW_DIR "$ENV{ALEPHW}")
endif()

set(UCONV_DIR "" CACHE PATH "Path to uconv root directory")
if(NOT UCONV_DIR AND DEFINED ENV{UCONV})
  set(UCONV_DIR "$ENV{UCONV}")
endif()

set(UCONV_BUILD_DIR "" CACHE PATH "Path to uconv build directory")
if(NOT UCONV_BUILD_DIR AND UCONV_DIR)
  set(UCONV_BUILD_DIR "${UCONV_DIR}/build")
endif()

set(JSON_PATH "" CACHE PATH "Path to nlohmann/json root (containing include/json.hpp)")
if(NOT JSON_PATH AND DEFINED ENV{JSON})
  set(JSON_PATH "$ENV{JSON}")
endif()

if(NOT ALEPHW_DIR)
  message(FATAL_ERROR "ALEPHW_DIR is not defined. Set -DALEPHW_DIR=/path/to/Aleph-w or export ALEPHW.")
endif()

if(NOT UCONV_DIR)
  message(FATAL_ERROR "UCONV_DIR is not defined. Set -DUCONV_DIR=/path/to/uconv or export UCONV.")
endif()

find_program(RUBY_EXECUTABLE ruby REQUIRED)
find_package(Threads REQUIRED)

set(_json_search_paths)
if(JSON_PATH)
  list(APPEND _json_search_paths "${JSON_PATH}" "${JSON_PATH}/include")
endif()
list(APPEND _json_search_paths "/usr/include" "/usr/include/nlohmann")

find_path(JSON_HPP_DIR json.hpp
  PATHS ${_json_search_paths}
  NO_DEFAULT_PATH
)

if(NOT JSON_HPP_DIR)
  find_path(JSON_HPP_DIR json.hpp)
endif()

if(NOT JSON_HPP_DIR)
  message(FATAL_ERROR "Could not find json.hpp. Set -DJSON_PATH=/path/to/json.")
endif()

set(_aleph_lib_hints
  "${ALEPHW_DIR}"
  "${ALEPHW_DIR}/build"
  "${ALEPHW_DIR}/build/lib"
  "${ALEPHW_DIR}/cmake-build-debug"
  "${ALEPHW_DIR}/cmake-build-debug/lib"
  "${ALEPHW_DIR}/build-clang"
  "${ALEPHW_DIR}/build-clang/lib"
  "${ALEPHW_DIR}/build-clang-smoke"
  "${ALEPHW_DIR}/build-clang-smoke/lib"
)

find_library(ALEPH_LIBRARY
  NAMES Aleph libAleph
  PATHS ${_aleph_lib_hints}
  NO_DEFAULT_PATH
)

if(NOT ALEPH_LIBRARY)
  find_library(ALEPH_LIBRARY NAMES Aleph libAleph)
endif()

if(NOT ALEPH_LIBRARY)
  message(FATAL_ERROR "Could not find Aleph library. Build Aleph-w first and/or set ALEPH_LIBRARY.")
endif()

set(_uconv_lib_hints)
if(UCONV_BUILD_DIR)
  list(APPEND _uconv_lib_hints
    "${UCONV_BUILD_DIR}/lib"
    "${UCONV_BUILD_DIR}"
  )
endif()
list(APPEND _uconv_lib_hints
  "${UCONV_DIR}/build/lib"
  "${UCONV_DIR}/cmake-build-debug/lib"
  "${UCONV_DIR}/build-clang/lib"
)

find_library(UCONV_LIBRARY
  NAMES uconv libuconv
  PATHS ${_uconv_lib_hints}
  NO_DEFAULT_PATH
)

if(NOT UCONV_LIBRARY)
  find_library(UCONV_LIBRARY NAMES uconv libuconv)
endif()

if(NOT UCONV_LIBRARY)
  message(FATAL_ERROR "Could not find uconv library. Build uconv first and/or set UCONV_LIBRARY.")
endif()

set(BACKPVT_UCONV_SANITIZED OFF)
if(UCONV_BUILD_DIR AND EXISTS "${UCONV_BUILD_DIR}/CMakeCache.txt")
  file(STRINGS "${UCONV_BUILD_DIR}/CMakeCache.txt" _uconv_sanitizers_line
       REGEX "^ENABLE_SANITIZERS:BOOL=")
  if(_uconv_sanitizers_line)
    string(REPLACE "ENABLE_SANITIZERS:BOOL=" "" _uconv_sanitizers_value
           "${_uconv_sanitizers_line}")
    if(_uconv_sanitizers_value STREQUAL "ON")
      set(BACKPVT_UCONV_SANITIZED ON)
    endif()
  endif()
endif()

set(BACKPVT_EXTRA_LINK_LIBS)
if(BACKPVT_UCONV_SANITIZED)
  find_library(ASAN_LIBRARY NAMES asan)
  find_library(UBSAN_LIBRARY NAMES ubsan)
  if(NOT ASAN_LIBRARY OR NOT UBSAN_LIBRARY)
    message(FATAL_ERROR
      "uconv build at '${UCONV_BUILD_DIR}' has ENABLE_SANITIZERS=ON, but "
      "libasan/libubsan were not found. Reconfigure back-pvt with a "
      "non-sanitized uconv build directory, for example: "
      "-DUCONV_BUILD_DIR='${UCONV_DIR}/build-clang-smoke'.")
  endif()
  list(APPEND BACKPVT_EXTRA_LINK_LIBS "${ASAN_LIBRARY}" "${UBSAN_LIBRARY}")
endif()

find_library(GSL_LIBRARY NAMES gsl REQUIRED)
find_library(GSLCBLAS_LIBRARY NAMES gslcblas REQUIRED)
find_library(M_LIBRARY NAMES m REQUIRED)

set(BACKPVT_WARN_FLAGS
  -Wall
  -Wextra
  -Wcast-align
  -Wno-sign-compare
  -Wno-write-strings
  -Wno-parentheses
)

set(BACKPVT_GEN_DIR "${CMAKE_BINARY_DIR}/generated")
set(BACKPVT_GEN_CORR_DIR "${BACKPVT_GEN_DIR}/correlations")
set(BACKPVT_GEN_LIB_DIR "${BACKPVT_GEN_DIR}/lib")

set(BACKPVT_GEN_CORR_SCRIPT "${CMAKE_SOURCE_DIR}/bin/gen-corr")
set(BACKPVT_BIBLIO_SCRIPT "${CMAKE_SOURCE_DIR}/bin/biblio")
set(BACKPVT_REFS_BIB "${CMAKE_SOURCE_DIR}/include/correlations/refs.bib")
set(BACKPVT_CORR_SYMBOLS "${CMAKE_SOURCE_DIR}/include/correlations/symbols")

file(GLOB BACKPVT_CORR_RB CONFIGURE_DEPENDS
  "${CMAKE_SOURCE_DIR}/include/correlations/*.rb"
)

set(BACKPVT_GENERATED_CORR_HEADERS)
set(BACKPVT_GENERATED_CORR_SOURCES)

foreach(rb_file IN LISTS BACKPVT_CORR_RB)
  get_filename_component(corr_name "${rb_file}" NAME_WE)
  get_filename_component(corr_rb_name "${rb_file}" NAME)
  set(out_h "${BACKPVT_GEN_CORR_DIR}/${corr_name}.H")
  set(out_cc "${BACKPVT_GEN_CORR_DIR}/${corr_name}.cc")

  add_custom_command(
    OUTPUT "${out_h}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_CORR_DIR}"
    COMMAND /bin/bash -lc "set -eo pipefail; cd '${CMAKE_SOURCE_DIR}/include/correlations'; PVT='${CMAKE_SOURCE_DIR}' '${RUBY_EXECUTABLE}' '${BACKPVT_GEN_CORR_SCRIPT}' -f '${corr_rb_name}' -H > '${out_h}'"
    DEPENDS "${rb_file}" "${BACKPVT_GEN_CORR_SCRIPT}" "${BACKPVT_CORR_SYMBOLS}" "${BACKPVT_REFS_BIB}"
    COMMENT "Generating ${corr_name}.H from ${corr_name}.rb"
    VERBATIM
  )

  add_custom_command(
    OUTPUT "${out_cc}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_CORR_DIR}"
    COMMAND /bin/bash -lc "set -eo pipefail; cd '${CMAKE_SOURCE_DIR}/include/correlations'; PVT='${CMAKE_SOURCE_DIR}' '${RUBY_EXECUTABLE}' '${BACKPVT_GEN_CORR_SCRIPT}' -f '${corr_rb_name}' -X > '${out_cc}'"
    DEPENDS "${rb_file}" "${BACKPVT_GEN_CORR_SCRIPT}" "${BACKPVT_CORR_SYMBOLS}" "${BACKPVT_REFS_BIB}"
    COMMENT "Generating ${corr_name}.cc from ${corr_name}.rb"
    VERBATIM
  )

  list(APPEND BACKPVT_GENERATED_CORR_HEADERS "${out_h}")
  list(APPEND BACKPVT_GENERATED_CORR_SOURCES "${out_cc}")
endforeach()

set(BACKPVT_BIBLIO_H "${BACKPVT_GEN_CORR_DIR}/biblios.H")
set(BACKPVT_BIBLIO_CC "${BACKPVT_GEN_LIB_DIR}/biblios.cc")

add_custom_command(
  OUTPUT "${BACKPVT_BIBLIO_H}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_CORR_DIR}"
  COMMAND /bin/bash -lc "set -eo pipefail; '${RUBY_EXECUTABLE}' '${BACKPVT_BIBLIO_SCRIPT}' -f '${BACKPVT_REFS_BIB}' -H > '${BACKPVT_BIBLIO_H}'"
  DEPENDS "${BACKPVT_BIBLIO_SCRIPT}" "${BACKPVT_REFS_BIB}"
  COMMENT "Generating biblios.H from refs.bib"
  VERBATIM
)

add_custom_command(
  OUTPUT "${BACKPVT_BIBLIO_CC}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_LIB_DIR}"
  COMMAND /bin/bash -lc "set -eo pipefail; '${RUBY_EXECUTABLE}' '${BACKPVT_BIBLIO_SCRIPT}' -f '${BACKPVT_REFS_BIB}' -C > '${BACKPVT_BIBLIO_CC}'"
  DEPENDS "${BACKPVT_BIBLIO_SCRIPT}" "${BACKPVT_REFS_BIB}" "${BACKPVT_BIBLIO_H}"
  COMMENT "Generating biblios.cc from refs.bib"
  VERBATIM
)

set(BACKPVT_GITVERSION_H "${BACKPVT_GEN_LIB_DIR}/gitversion.H")
if(EXISTS "${CMAKE_SOURCE_DIR}/.git")
  add_custom_command(
    OUTPUT "${BACKPVT_GITVERSION_H}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_LIB_DIR}"
    COMMAND /bin/bash -lc "set -eo pipefail; hash=$(git -C '${CMAKE_SOURCE_DIR}' rev-parse HEAD); printf '# define GITVERSION \"%s\"\\n' \"$hash\" > '${BACKPVT_GITVERSION_H}'"
    DEPENDS "${CMAKE_SOURCE_DIR}/.git/HEAD"
    COMMENT "Generating gitversion.H"
    VERBATIM
  )
else()
  file(MAKE_DIRECTORY "${BACKPVT_GEN_LIB_DIR}")
  file(WRITE "${BACKPVT_GITVERSION_H}" "# define GITVERSION \"unknown\"\n")
endif()

set(BACKPVT_PVT_CC "${BACKPVT_GEN_LIB_DIR}/pvt.cc")
set(_backpvt_concat_inputs
  "${CMAKE_SOURCE_DIR}/lib/pvt-tuner.cc"
  "${CMAKE_SOURCE_DIR}/lib/biblio-vars.cc"
  "${BACKPVT_BIBLIO_CC}"
  "${CMAKE_SOURCE_DIR}/lib/correlations-vars.cc"
  ${BACKPVT_GENERATED_CORR_SOURCES}
)

set(BACKPVT_CONCAT_INPUTS_SHELL "")
foreach(_input IN LISTS _backpvt_concat_inputs)
  string(APPEND BACKPVT_CONCAT_INPUTS_SHELL " '${_input}'")
endforeach()

add_custom_command(
  OUTPUT "${BACKPVT_PVT_CC}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${BACKPVT_GEN_LIB_DIR}"
  COMMAND /bin/bash -lc "set -eo pipefail; cat${BACKPVT_CONCAT_INPUTS_SHELL} > '${BACKPVT_PVT_CC}'"
  DEPENDS
    "${CMAKE_SOURCE_DIR}/lib/pvt-tuner.cc"
    "${CMAKE_SOURCE_DIR}/lib/biblio-vars.cc"
    "${CMAKE_SOURCE_DIR}/lib/correlations-vars.cc"
    "${BACKPVT_BIBLIO_CC}"
    ${BACKPVT_GENERATED_CORR_SOURCES}
  COMMENT "Generating monolithic pvt.cc"
  VERBATIM
)

set(BACKPVT_LIB_SOURCES
  "${BACKPVT_PVT_CC}"
)

add_library(pvt STATIC
  ${BACKPVT_LIB_SOURCES}
  ${BACKPVT_GENERATED_CORR_HEADERS}
  "${BACKPVT_BIBLIO_H}"
  "${BACKPVT_GITVERSION_H}"
)

set(BACKPVT_INCLUDE_DIRS
  "${CMAKE_SOURCE_DIR}/include"
  "${BACKPVT_GEN_DIR}"
  "${BACKPVT_GEN_CORR_DIR}"
  "${BACKPVT_GEN_LIB_DIR}"
  "${ALEPHW_DIR}"
  "${UCONV_DIR}/include"
  "${JSON_HPP_DIR}"
)

if(UCONV_BUILD_DIR)
  list(APPEND BACKPVT_INCLUDE_DIRS
    "${UCONV_BUILD_DIR}/generated"
    "${UCONV_BUILD_DIR}/generated/units"
  )
endif()

# Keep include order: local compatibility headers must win over uconv headers.
target_include_directories(pvt
  PUBLIC
    ${BACKPVT_INCLUDE_DIRS}
)

target_compile_options(pvt PRIVATE ${BACKPVT_WARN_FLAGS})

target_link_libraries(pvt
  PUBLIC
    "${UCONV_LIBRARY}"
    "${ALEPH_LIBRARY}"
    "${GSL_LIBRARY}"
    "${GSLCBLAS_LIBRARY}"
    "${M_LIBRARY}"
    Threads::Threads
    ${BACKPVT_EXTRA_LINK_LIBS}
)

if(BACKPVT_BUILD_TESTS)
  set(BACKPVT_TEST_SRCS
    test-all-units-1.cc
    test-conversion.cc
    test-corr.cc
    test-seq.cc
    test-biblio.cc
    test-json.cc
    test-tuning.cc
    test-analyse.cc
    test-empirical-json.cc
    tuner.cc
    ztuner.cc
    test-def-corr.cc
    test-calibrate.cc
    test-par.cc
    plot.cc
    cplot.cc
    test-exception.cc
    vector-conversion.cc
    test-pvt-data.cc
    test-adjust.cc
    test-grid.cc
    gen-grid-test.cc
    ttuner.cc
  )

  foreach(test_src IN LISTS BACKPVT_TEST_SRCS)
    get_filename_component(test_name "${test_src}" NAME_WE)
    add_executable("${test_name}" "tests/${test_src}")
    target_compile_options("${test_name}" PRIVATE ${BACKPVT_WARN_FLAGS})
    target_include_directories("${test_name}" PRIVATE ${BACKPVT_INCLUDE_DIRS})
    target_link_libraries("${test_name}" PRIVATE pvt)
  endforeach()

  # Imake backend aliases.
  add_custom_target(backend_aliases ALL
    DEPENDS test-conversion test-corr cplot ttuner ztuner vector-conversion
  )

  add_custom_command(TARGET backend_aliases POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:test-conversion>" "${CMAKE_BINARY_DIR}/backend-conversion"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:test-corr>" "${CMAKE_BINARY_DIR}/backend-corr"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:cplot>" "${CMAKE_BINARY_DIR}/backend-cplot"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:ttuner>" "${CMAKE_BINARY_DIR}/backend-ttuner"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:ztuner>" "${CMAKE_BINARY_DIR}/backend-ztuner"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:vector-conversion>" "${CMAKE_BINARY_DIR}/backend-vector-conversion"
    VERBATIM
  )
endif()

message(STATUS "Aleph-w directory : ${ALEPHW_DIR}")
message(STATUS "Aleph library     : ${ALEPH_LIBRARY}")
message(STATUS "uconv directory   : ${UCONV_DIR}")
message(STATUS "uconv library     : ${UCONV_LIBRARY}")
message(STATUS "uconv sanitized   : ${BACKPVT_UCONV_SANITIZED}")
message(STATUS "json.hpp include  : ${JSON_HPP_DIR}")
