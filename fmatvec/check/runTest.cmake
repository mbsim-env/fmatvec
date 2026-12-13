# Helper script to run a single CTest test and, optionally, to compare its
# standard output with a reference file.
#
# Parameters (passed with -D):
#   COMMAND        - list; the command line to run
#   ADD_TO_PATH    - if set, this directory is appended to PATH before running
#   OUTPUT_FILE    - if set, the standard output of the command is written to this file
#   REFERENCE_FILE - if set, OUTPUT_FILE is compared with this file after the run
#   DIFF_PROGRAM   - program used for the comparison (diff on Unix, fc on Windows)

# Extend PATH (needed to find shared libraries on Windows).
if(DEFINED ADD_TO_PATH AND NOT ADD_TO_PATH STREQUAL "")
  if(WIN32)
    set(ENV{PATH} "$ENV{PATH};${ADD_TO_PATH}")
  else()
    set(ENV{PATH} "$ENV{PATH}:${ADD_TO_PATH}")
  endif()
endif()

# drop empty list entries, e.g. when no launcher (valgrind/wine) is used
set(command)
foreach(arg IN LISTS COMMAND)
  if(NOT arg STREQUAL "")
    list(APPEND command "${arg}")
  endif()
endforeach()

if(NOT command)
  message(FATAL_ERROR "No command given")
endif()

if(DEFINED OUTPUT_FILE AND NOT OUTPUT_FILE STREQUAL "")
  execute_process(
    COMMAND ${command}
    OUTPUT_FILE "${OUTPUT_FILE}"
    RESULT_VARIABLE result)
else()
  execute_process(
    COMMAND ${command}
    RESULT_VARIABLE result)
endif()

if(NOT result EQUAL 0)
  message(FATAL_ERROR "Command failed with exit code ${result}: ${command}")
endif()

if(DEFINED REFERENCE_FILE AND NOT REFERENCE_FILE STREQUAL "")
  if(NOT DEFINED OUTPUT_FILE OR OUTPUT_FILE STREQUAL "")
    message(FATAL_ERROR "REFERENCE_FILE is set but OUTPUT_FILE is not")
  endif()
  if(NOT DEFINED DIFF_PROGRAM OR DIFF_PROGRAM STREQUAL "")
    message(FATAL_ERROR "REFERENCE_FILE is set but DIFF_PROGRAM is not")
  endif()
  file(TO_NATIVE_PATH "${REFERENCE_FILE}" reference_file_native) # fc.exe cannot handle forward slashes in its first argument
  file(TO_NATIVE_PATH "${OUTPUT_FILE}" output_file_native)
  execute_process(
    COMMAND "${DIFF_PROGRAM}" "${reference_file_native}" "${output_file_native}"
    RESULT_VARIABLE diff_result)
  if(NOT diff_result EQUAL 0)
    message(FATAL_ERROR "Output differs from the reference file '${REFERENCE_FILE}'")
  endif()
endif()
