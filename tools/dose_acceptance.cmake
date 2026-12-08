# End-to-end dose assurance scenarios for the thermal-replay CLI.
# Required variables:
#   PROGRAM  path to the thermal-replay executable (Release or ASan)
#   PULSE    fixtures/dose_pulse.plan (independent analytic short pulse)
#   NOOVER   fixtures/dose_noover.plan (no over-temperature case)
#   ROOT     fresh working directory for bundle outputs
#
# The script exercises:
#   * a compute cap too small for any refinement -> explicit unconfirmed rows
#     with a reason, while the committed dose value is still reported;
#   * a cap that funds only factor 2 -> per-phase statuses can differ;
#   * an adequate cap + budget -> confirmed refined dose;
#   * the zero-dose no-over-temperature case -> confirmed exactly zero;
#   * budgeted stop-after + resume produces byte-identical summary and
#     checkpoint to an uninterrupted budgeted full run.
cmake_minimum_required(VERSION 3.16)
if(NOT DEFINED PROGRAM OR NOT DEFINED PULSE OR NOT DEFINED NOOVER OR NOT DEFINED ROOT)
    message(FATAL_ERROR "PROGRAM, PULSE, NOOVER and ROOT are required")
endif()

file(REMOVE_RECURSE "${ROOT}")
file(MAKE_DIRECTORY "${ROOT}")

function(run_case NAME CASE OUTDIR)
    execute_process(COMMAND "${PROGRAM}" "${CASE}" --output "${ROOT}/${OUTDIR}" ${ARGN}
        RESULT_VARIABLE code OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr
        TIMEOUT 180)
    if(NOT code EQUAL 0)
        message(FATAL_ERROR "${NAME} failed (exit ${code}):\n${stdout}\n${stderr}")
    endif()
    set("${NAME}_STDOUT" "${stdout}" PARENT_SCOPE)
endfunction()

function(read_report OUTVAR PATH)
    file(READ "${PATH}" content)
    set(${OUTVAR} "${content}" PARENT_SCOPE)
endfunction()

# --- Scenario 1: tight compute cap blocks every refinement rung -----------
run_case(TIGHT "${PULSE}" tight
    --dose-budget 0.35 --dose-compute-cap 17)
if(NOT TIGHT_STDOUT MATCHES "dose_verdict=unconfirmed dose_rows=2 dose_confirmed=0 dose_unconfirmed=2 dose_spent_cell_steps=0 dose_cap_cell_steps=17")
    message(FATAL_ERROR "tight cap summary line wrong: ${TIGHT_STDOUT}")
endif()
read_report(tight_dose "${ROOT}/tight/dose.csv")
foreach(phase pulse cool)
    if(NOT tight_dose MATCHES "${phase},core,[0-9.eE+-]+,unconfirmed,[0-9.eE+-]+,,,,compute-cap-too-small")
        message(FATAL_ERROR "tight dose.csv missing unconfirmed cap row for ${phase}:\n${tight_dose}")
    endif()
endforeach()
read_report(tight_summary "${ROOT}/tight/summary.csv")
if(NOT tight_summary MATCHES "dose_K_cell_s,max_iterations,max_residual_W")
    message(FATAL_ERROR "summary.csv missing dose column:\n${tight_summary}")
endif()
if(NOT tight_summary MATCHES "pulse,0,1500,core,3," OR NOT tight_summary MATCHES "cool,1500,4500,core,6,")
    message(FATAL_ERROR "phase boundary rows missing from tight summary")
endif()

# --- Scenario 2: cap funds exactly factor 2; row statuses diverge ---------
run_case(MID "${PULSE}" mid
    --dose-budget 0.35 --dose-compute-cap 18)
if(NOT MID_STDOUT MATCHES "dose_verdict=unconfirmed dose_rows=2 dose_confirmed=1 dose_unconfirmed=1 dose_spent_cell_steps=18 dose_cap_cell_steps=18")
    message(FATAL_ERROR "mid cap summary line wrong: ${MID_STDOUT}")
endif()
read_report(mid_dose "${ROOT}/mid/dose.csv")
if(NOT mid_dose MATCHES "pulse,core,[0-9.eE+-]+,unconfirmed,[0-9.eE+-]+,0\\.965[0-9]*,10\\.523[0-9]*,1,error-above-budget-cap-reached")
    message(FATAL_ERROR "mid pulse row should stay unconfirmed with cap reason:\n${mid_dose}")
endif()
if(NOT mid_dose MATCHES "cool,core,[0-9.eE+-]+,confirmed,[0-9.eE+-]+,0\\.182[0-9]*,4\\.614[0-9]*,1,within-budget")
    message(FATAL_ERROR "mid cool row should confirm at factor 2:\n${mid_dose}")
endif()
read_report(mid_ladder "${ROOT}/mid/dose_ladder.csv")
if(NOT mid_ladder MATCHES "pulse,core,1,2,0\\.25,18,10\\.523")
    message(FATAL_ERROR "mid ladder missing factor-2 rung:\n${mid_ladder}")
endif()

# --- Scenario 3: adequate cap reaches factor 8; both rows confirm ---------
run_case(OK "${PULSE}" fine
    --dose-budget 0.35 --dose-compute-cap 200)
if(NOT OK_STDOUT MATCHES "dose_verdict=confirmed dose_rows=2 dose_confirmed=2 dose_unconfirmed=0 dose_spent_cell_steps=126 dose_cap_cell_steps=200")
    message(FATAL_ERROR "adequate cap summary line wrong: ${OK_STDOUT}")
endif()
read_report(ok_dose "${ROOT}/fine/dose.csv")
if(NOT ok_dose MATCHES "pulse,core,[0-9.eE+-]+,confirmed,[0-9.eE+-]+,0\\.263[0-9]*,11\\.296[0-9]*,3,within-budget")
    message(FATAL_ERROR "fine pulse confirmed row mismatch:\n${ok_dose}")
endif()
if(NOT ok_dose MATCHES "cool,core,[0-9.eE+-]+,confirmed,[0-9.eE+-]+,0\\.033[0-9]*,4\\.505[0-9]*,3,within-budget")
    message(FATAL_ERROR "fine cool confirmed row mismatch:\n${ok_dose}")
endif()
read_report(ok_ladder "${ROOT}/fine/dose_ladder.csv")
if(NOT ok_ladder MATCHES "pulse,core,3,8,0\\.0625,72,11\\.296")
    message(FATAL_ERROR "fine ladder missing factor-8 rung:\n${ok_ladder}")
endif()

# The authoritative plan-step dose in summary.csv is identical whether the
# verification is blocked or confirmed: assurance never rewrites the ledger.
file(SHA256 "${ROOT}/tight/summary.csv" tight_hash)
file(SHA256 "${ROOT}/fine/summary.csv" fine_hash)
if(NOT tight_hash STREQUAL fine_hash)
    message(FATAL_ERROR "summary dose ledger changed between budget runs: ${tight_hash} vs ${fine_hash}")
endif()

# --- Scenario 4: no-over-temperature case is exactly zero ----------------
run_case(NOOVER "${NOOVER}" noover
    --dose-budget 0 --dose-compute-cap 1000)
if(NOT NOOVER_STDOUT MATCHES "dose_verdict=confirmed dose_rows=2 dose_confirmed=2 dose_unconfirmed=0")
    message(FATAL_ERROR "no-over case should confirm: ${NOOVER_STDOUT}")
endif()
read_report(noover_dose "${ROOT}/noover/dose.csv")
foreach(phase pulse cool)
    if(NOT noover_dose MATCHES "${phase},core,0,confirmed,0,0,0,4,within-budget")
        message(FATAL_ERROR "no-over ${phase} row should be exactly zero confirmed:\n${noover_dose}")
    endif()
endforeach()

# --- Scenario 5: budgeted stop-after + resume matches direct full run -----
run_case(DIRECT "${PULSE}" direct
    --dose-budget 0.35 --dose-compute-cap 1000)
run_case(PARTIAL "${PULSE}" partial
    --stop-after pulse --dose-budget 0.35 --dose-compute-cap 1000)
if(NOT PARTIAL_STDOUT MATCHES "completed_phases=1 time_ms=1500")
    message(FATAL_ERROR "partial boundary wrong: ${PARTIAL_STDOUT}")
endif()
if(NOT PARTIAL_STDOUT MATCHES "dose_verdict=confirmed dose_rows=1 dose_confirmed=1")
    message(FATAL_ERROR "partial dose verdict wrong: ${PARTIAL_STDOUT}")
endif()
run_case(RESUMED "${PULSE}" resumed
    --resume "${ROOT}/partial/checkpoint.txt"
    --dose-budget 0.35 --dose-compute-cap 1000)
if(NOT RESUMED_STDOUT MATCHES "completed_phases=2 time_ms=4500")
    message(FATAL_ERROR "resumed boundary wrong: ${RESUMED_STDOUT}")
endif()
file(SHA256 "${ROOT}/direct/summary.csv" direct_summary_hash)
file(SHA256 "${ROOT}/resumed/summary.csv" resumed_summary_hash)
if(NOT direct_summary_hash STREQUAL resumed_summary_hash)
    message(FATAL_ERROR "summary.csv differs after budgeted resume")
endif()
file(SHA256 "${ROOT}/direct/checkpoint.txt" direct_checkpoint_hash)
file(SHA256 "${ROOT}/resumed/checkpoint.txt" resumed_checkpoint_hash)
if(NOT direct_checkpoint_hash STREQUAL resumed_checkpoint_hash)
    message(FATAL_ERROR "checkpoint.txt differs after budgeted resume (dose attribution drift)")
endif()
read_report(partial_dose "${ROOT}/partial/dose.csv")
read_report(direct_dose "${ROOT}/direct/dose.csv")
if(NOT partial_dose MATCHES "pulse,core,[0-9.eE+-]+,confirmed,[0-9.eE+-]+,0\\.134[0-9]*,11\\.430[0-9]*,4,within-budget")
    message(FATAL_ERROR "partial pulse factor-16 verdict mismatch:\n${partial_dose}")
endif()
if(NOT direct_dose MATCHES "pulse,core,[0-9.eE+-]+,confirmed,[0-9.eE+-]+,0\\.134[0-9]*,11\\.430[0-9]*,4,within-budget")
    message(FATAL_ERROR "direct pulse factor-16 verdict mismatch:\n${direct_dose}")
endif()

message(STATUS "dose acceptance scenarios passed with ${PROGRAM}")
message(STATUS "tight=${TIGHT_STDOUT}")
message(STATUS "mid=${MID_STDOUT}")
message(STATUS "fine=${OK_STDOUT}")
message(STATUS "noover=${NOOVER_STDOUT}")
message(STATUS "resume hashes match direct")
