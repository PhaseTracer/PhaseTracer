file(GLOB TEST_FILES CONFIGURE_DEPENDS test*.cpp)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)

find_package(NLopt REQUIRED)

link_libraries(
  phasetracer
  effectivepotential
  ${NLopt_LIBRARIES}
)

add_executable(unit_tests catch_main.cpp ${TEST_FILES})

# One ctest entry per group. Every TEST_CASE carries exactly one of these tags,
# so that a failure in ctest names the class that failed.
set(UNIT_TEST_GROUPS
  PhaseFinder
  TransitionFinder
  ActionCalculator
  FalseVacuumDecayRate
  EquationOfState
  FriedmannEvolution
  ThermoFinder
  GravWaveCalculator
  Detector
  Potential
  Config
  Runner
  Misc
)

set(UNTAGGED_FILTER "")
foreach(group ${UNIT_TEST_GROUPS})
  # --warn NoTests makes a group with no matching test cases fail, e.g. after a typo in a tag
  add_test(NAME ${group} COMMAND unit_tests "[${group}]" --warn NoTests)
  string(APPEND UNTAGGED_FILTER "~[${group}]")
endforeach()

# Runs any test case that is missing a group tag, so that it is not silently skipped
add_test(NAME Untagged COMMAND unit_tests "${UNTAGGED_FILTER}")
