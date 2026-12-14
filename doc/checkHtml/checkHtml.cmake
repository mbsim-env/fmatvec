# Wrapper which validates HTML files with the nu-html validator.
#
# This file is dual-purpose:
#   * As a script:  cmake -P checkHtml.cmake <file>...
#   * As a module:  include(checkHtml.cmake)
#                   fmatvec_check_html(<file>...)
#
# If java or the nu-html validator is not available the check is
# skipped with a warning and the command still succeed.

function(fmatvec_check_html)
  # Collect the files to validate.
  set(files ${ARGN})

  find_program(JAVA NAMES java java.exe)
  if(NOT JAVA)
    message("Warning: Skipping HTML validation check. 'java' program not found.")
    return()
  endif()

  execute_process(COMMAND "${JAVA}" nu.validator.client.SimpleCommandLineValidator --version
    OUTPUT_QUIET ERROR_QUIET RESULT_VARIABLE result)
  if(NOT result STREQUAL "0")
    message("Warning: Skipping HTML validation check. nu-html validator jar-file not found in CLASSPATH.")
    return()
  endif()

  message("HTML validation using nu-html validator of files:")
  foreach(file IN LISTS files)
    message("${file}")
  endforeach()

  execute_process(COMMAND "${JAVA}" nu.validator.client.SimpleCommandLineValidator --no-langdetect --skip-non-html ${files}
    RESULT_VARIABLE result)
  if(NOT result STREQUAL "0")
    message(FATAL_ERROR "HTML validation failed (${result}).")
  endif()
endfunction()

# When this file is run via "cmake -P", run the check with the arguments which
# follow "-P <this-file>". When it is included as a module, only fmatvec_check_html()
# is defined and the caller invokes it explicitly.
if(DEFINED CMAKE_SCRIPT_MODE_FILE AND CMAKE_SCRIPT_MODE_FILE STREQUAL CMAKE_CURRENT_LIST_FILE)
  set(arguments)
  math(EXPR index 3)
  while(index LESS CMAKE_ARGC)
    list(APPEND arguments "${CMAKE_ARGV${index}}")
    math(EXPR index "${index} + 1")
  endwhile()
  fmatvec_check_html(${arguments})
endif()
