# Wrapper which runs the MathJax check of HTML files with node.
#
# Usage: cmake -P checkMathJax.cmake <file-or-directory>...
#
# This is the portable replacement for the former checkMathJax.sh shell
# script; it works on Linux and Windows. If node is not found the check is
# skipped with a warning and the command still succeeds, like before.

# Collect the arguments which follow "-P <this-file>".
set(arguments)
math(EXPR index 3)
while(index LESS CMAKE_ARGC)
  list(APPEND arguments "${CMAKE_ARGV${index}}")
  math(EXPR index "${index} + 1")
endwhile()

find_program(NODE NAMES node node.exe)
if(NOT NODE)
  message("Warning: Skipping MathJax check. 'node' program not found.")
  return()
endif()

execute_process(
  COMMAND "${NODE}" "${CMAKE_CURRENT_LIST_DIR}/checkMathJax.js" ${arguments}
  RESULT_VARIABLE result)

if(NOT result STREQUAL "0")
  message(FATAL_ERROR "MathJax check failed (${result}).")
endif()
