cmake_minimum_required(VERSION 3.10)

################################################################################
# Define how the test executables are launched
################################################################################
set(EXEC_LAUNCHER_ARGS "")
if( WIN32 )
  find_program(DIFF NAMES diff fc)
  if(CMAKE_CROSSCOMPILING) # should be true in case CMAKE_SYSTEM_NAME is set (differently) to current working platform;
                           # 'cmake ... -DCMAKE_TOOLCHAIN_FILE=/context/toolchain-mingw64.cmake ...'
                           # will trigger that behaviour, see https://cmake.org/cmake/help/latest/variable/CMAKE_CROSSCOMPILING.html 
    find_program(EXEC_LAUNCHER NAMES wine)
  else()
    set(EXEC_LAUNCHER "")
  endif()
else()
  find_program(DIFF NAMES diff)
  if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    find_program(EXEC_LAUNCHER NAMES valgrind)
    if(EXEC_LAUNCHER)
      set(EXEC_LAUNCHER_ARGS
          --gen-suppressions=all
          --suppressions=${CMAKE_CURRENT_SOURCE_DIR}/valgrindtestast.supp
          --error-exitcode=200
          --num-callers=150
          --leak-check=full
          --show-reachable=yes)
    else()
      set(EXEC_LAUNCHER "")
    endif()
  else()
    set(EXEC_LAUNCHER "")
  endif()
endif()

if(BUILD_TESTING)

################################################################################
# generate test executables
################################################################################
add_executable(testfunction
               "testfunction.cc"
               )

target_include_directories(testfunction
   PRIVATE
   $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
   $<BUILD_INTERFACE:${FMATVEC_CONFIG_INCLUDE}>
)

target_link_libraries(testfunction fmatvec)

add_executable(testast
               "testast.cc"
               )
add_executable(testast_performance
               "testast_performance.cc"
               )

target_include_directories(testast
   PRIVATE
   $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
   $<BUILD_INTERFACE:${FMATVEC_CONFIG_INCLUDE}>
)
target_include_directories(testast_performance
   PRIVATE
   $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
   $<BUILD_INTERFACE:${FMATVEC_CONFIG_INCLUDE}>
)

target_link_libraries(testast fmatvec)
target_link_libraries(testast_performance fmatvec)

add_executable(testsymfunction
               "testsymfunction.cc"
               )

add_executable(testsymfunction_performance
               "testsymfunction_performance.cc"
               )

target_include_directories(testsymfunction
   PRIVATE
   $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
   $<BUILD_INTERFACE:${FMATVEC_CONFIG_INCLUDE}>
)

target_include_directories(testsymfunction_performance
   PRIVATE
   $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}>
   $<BUILD_INTERFACE:${FMATVEC_CONFIG_INCLUDE}>
)

target_link_libraries(testsymfunction fmatvec)
target_link_libraries(testsymfunction_performance fmatvec)

################################################################################
# define the tests, which are run by ctest
################################################################################
# Add one ctest test. Tests writing a reference output are run through
# runTest.cmake, which redirects the output and diffs it against the
# reference file.
#
# Usage: fmatvec_add_test(<test-name> <target> [REFERENCE <ref-file>] [ENVIRONMENT <var=value>...])
function(fmatvec_add_test testName testTarget)
  cmake_parse_arguments(ARG "" "REFERENCE" "ENVIRONMENT" ${ARGN})

  # Environment and launcher (valgrind/wine) form a common command prefix.
  set(command)
  if(ARG_ENVIRONMENT)
    list(APPEND command ${CMAKE_COMMAND} -E env ${ARG_ENVIRONMENT})
  endif()
  if(EXEC_LAUNCHER)
    list(APPEND command ${EXEC_LAUNCHER} ${EXEC_LAUNCHER_ARGS})
  endif()
  list(APPEND command $<TARGET_FILE:${testTarget}>)

  # On Windows the library directory must be added to PATH at runtime. This
  # cannot be part of the command passed with -DCOMMAND, since the PATH
  # separator ';' would be interpreted as CMake list separator, so it is
  # passed separately and evaluated in runTest.cmake.
  set(pathArgument)
  if(WIN32)
    set(pathArgument "-DADD_TO_PATH=$<TARGET_FILE_DIR:fmatvec>")
  endif()

  if(ARG_REFERENCE)
    add_test(NAME ${testName}
             COMMAND ${CMAKE_COMMAND}
                     "-DCOMMAND=${command}"
                     ${pathArgument}
                     "-DOUTPUT_FILE=${CMAKE_CURRENT_BINARY_DIR}/${testName}.out"
                     "-DREFERENCE_FILE=${ARG_REFERENCE}"
                     "-DDIFF_PROGRAM=${DIFF}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/runTest.cmake")
  else()
    add_test(NAME ${testName}
             COMMAND ${CMAKE_COMMAND}
                     "-DCOMMAND=${command}"
                     ${pathArgument}
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/runTest.cmake")
  endif()
endfunction()

fmatvec_add_test(testsymfunction testsymfunction
    REFERENCE "${CMAKE_CURRENT_SOURCE_DIR}/testsymfunction.ref")
fmatvec_add_test(testsymfunction_performance testsymfunction_performance)

fmatvec_add_test(testast testast
    ENVIRONMENT "FMATVEC_DEBUG_SYMBOLICEXPRESSION_UUID=1"
    REFERENCE "$<IF:$<CONFIG:Debug>,${CMAKE_CURRENT_SOURCE_DIR}/testast.ref,>")
fmatvec_add_test(testast_performance testast_performance)

fmatvec_add_test(testfunction testfunction)

endif()
