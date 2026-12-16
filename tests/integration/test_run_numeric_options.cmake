if(NOT DEFINED WAKE)
  message(FATAL_ERROR "Pass the tested Wake executable with -DWAKE")
endif()

# An unknown scenario makes old binaries stop after parsing, without launching
# the simulation. The option error must take priority over that lookup.
function(check_invalid flag expected)
  execute_process(
    COMMAND "${WAKE}" run no-such-test-scenario "${flag}" ${ARGN}
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
    TIMEOUT 10
  )
  if(NOT status STREQUAL "1" OR NOT error MATCHES "${expected}" OR output MATCHES "Launching")
    message(FATAL_ERROR "${flag} ${ARGN}: expected ${expected} and exit 1; got ${status}: ${error}")
  endif()
endfunction()

check_invalid("--steps" "Invalid value for --steps" nope)
check_invalid("-n" "Invalid value for -n" 4ms)
check_invalid("--interval" "Invalid value for --interval" -1)
check_invalid("--steps" "Invalid value for --steps" 18446744073709551616)
check_invalid("--render-rate" "Invalid value for --render-rate" 0)
check_invalid("--fps" "Invalid value for --fps" nan)
check_invalid("--fps" "Invalid value for --fps" 12.5junk)
check_invalid("--fps" "Invalid value for --fps" -0.5)
check_invalid("--fps" "Invalid value for --fps" 1e3000)
check_invalid("--steps" "Missing value for --steps")
check_invalid("--fps" "Missing value for --fps")

check_invalid("--scenario" "Missing value for --scenario")
check_invalid("--export" "Missing value for --export")
check_invalid("--export" "Missing value for --export" "--headless")
check_invalid("--hedless" "Unknown run option: --hedless")
check_invalid("extra-scenario" "Unexpected positional argument: extra-scenario")
