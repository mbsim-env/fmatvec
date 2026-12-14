# Wrapper which runs the MathJax check of HTML files with node.
#
# This file is dual-purpose:
#   * As a script:  cmake -P checkMathJax.cmake <file-or-directory>...
#   * As a module:  include(checkMathJax.cmake)
#                   fmatvec_check_mathjax(<file-or-directory>...)
#
# If node is not found the check is skipped with a warning and the
# command still succeeds.

# Remember where this file (and hence checkMathJax.js) is located. A function
# cannot use CMAKE_CURRENT_LIST_DIR for this, because that refers to the file
# of the caller when the function is invoked (CMAKE_CURRENT_FUNCTION_LIST_DIR
# is only available since CMake 3.17).
set(_fmatvec_check_mathjax_dir "${CMAKE_CURRENT_LIST_DIR}")

function(fmatvec_check_mathjax)
  # Collect the files and directories to check.
  set(paths ${ARGN})

  find_program(NODE NAMES node node.exe)
  if(NOT NODE)
    message("Warning: Skipping MathJax check. 'node' program not found.")
    return()
  endif()

  execute_process(COMMAND "${NODE}" "${_fmatvec_check_mathjax_dir}/checkMathJax.js" ${paths} RESULT_VARIABLE result)

  if(NOT result STREQUAL "0")
    message(FATAL_ERROR "MathJax check failed (${result}).")
  endif()
endfunction()

# When this file is run via "cmake -P", run the check with the arguments which
# follow "-P <this-file>". When it is included as a module, only
# fmatvec_check_mathjax() is defined and the caller invokes it explicitly.
if(DEFINED CMAKE_SCRIPT_MODE_FILE AND CMAKE_SCRIPT_MODE_FILE STREQUAL CMAKE_CURRENT_LIST_FILE)
  set(arguments)
  math(EXPR index 3)
  while(index LESS CMAKE_ARGC)
    list(APPEND arguments "${CMAKE_ARGV${index}}")
    math(EXPR index "${index} + 1")
  endwhile()
  fmatvec_check_mathjax(${arguments})
endif()
