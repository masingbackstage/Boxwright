# Physics core: pure C++20, no JUCE. Layered targets (ARCHITECTURE.md §2, constraint test 7).
# Each module globs its own sources: core/src/<module>/*.cpp, tests in core/tests/<module>/*.cpp.

function(bw_module name)
  cmake_parse_arguments(M "" "" "DEPS" ${ARGN})
  file(GLOB _src CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/${name}/*.cpp)
  add_library(bw_${name} STATIC ${_src})
  target_include_directories(bw_${name} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_link_libraries(bw_${name} PUBLIC ${M_DEPS} PRIVATE bw_flags)
  target_compile_features(bw_${name} PUBLIC cxx_std_20)
endfunction()

# Lowest layer
bw_module(math    DEPS bw_pocketfft)
bw_module(io      DEPS bw_math)
# synth may ONLY depend on math (no config, no geometry) — enforced by tests/constraint.
bw_module(synth   DEPS bw_math)
bw_module(config  DEPS bw_math nlohmann_json::nlohmann_json)
# Physics sub-models
bw_module(driver     DEPS bw_config)
bw_module(radiation  DEPS bw_math)
bw_module(cavity     DEPS bw_config bw_radiation bw_eigen)
# Panels (phase 4, MODEL §9): plate modes, coupling and radiation of the six walls; uses the cavity's coupling interface.
bw_module(panel      DEPS bw_config bw_radiation bw_cavity bw_eigen)
bw_module(structure  DEPS bw_config bw_eigen)
bw_module(waveguide  DEPS bw_config bw_radiation bw_structure bw_eigen)
bw_module(mic        DEPS bw_config bw_radiation)
# Breakup fitting tool (MODEL §3.5): a driver-alone forward model composed from the modules above; no solve dependency.
bw_module(fit        DEPS bw_config bw_driver bw_structure bw_waveguide bw_radiation bw_io bw_math)
bw_module(solve      DEPS bw_driver bw_cavity bw_panel bw_radiation bw_structure bw_waveguide bw_mic bw_synth bw_io)

add_library(boxwright_core INTERFACE)
target_link_libraries(boxwright_core INTERFACE bw_solve bw_fit)

if(BW_BUILD_TESTS)
  include(Catch)
  file(GLOB_RECURSE _tests CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
  add_executable(bw_core_tests ${_tests})
  target_link_libraries(bw_core_tests PRIVATE boxwright_core bw_flags Catch2::Catch2WithMain)
  target_compile_definitions(bw_core_tests PRIVATE BW_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data"
                                                   BW_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
  catch_discover_tests(bw_core_tests DISCOVERY_MODE PRE_TEST)
endif()

# Constraint test 7b (MODEL §16): link-time probes against the synth target alone. The "ok" probe must build
# and run; the "bad" probe references configuration code and must fail to link (WILL_FAIL).
if(BW_BUILD_TESTS)
  add_executable(bw_synth_probe_ok probes/synth_probe_ok.cpp)
  target_link_libraries(bw_synth_probe_ok PRIVATE bw_synth bw_flags)
  add_test(NAME "test7b: probe linked only against synth builds and runs" COMMAND bw_synth_probe_ok)
  set_tests_properties("test7b: probe linked only against synth builds and runs" PROPERTIES LABELS "validation")

  # The bad probe is compiled as part of the normal build (so the expected failure can only be the link step).
  add_library(bw_synth_probe_bad_compiles OBJECT probes/synth_probe_bad.cpp)
  target_link_libraries(bw_synth_probe_bad_compiles PRIVATE bw_synth bw_flags)
  add_executable(bw_synth_probe_bad EXCLUDE_FROM_ALL probes/synth_probe_bad.cpp)
  target_link_libraries(bw_synth_probe_bad PRIVATE bw_synth bw_flags)
  add_test(NAME "test7b: probe using config code linked only against synth fails to link"
           COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR} --target bw_synth_probe_bad --config $<CONFIG>)
  set_tests_properties("test7b: probe using config code linked only against synth fails to link"
                       PROPERTIES WILL_FAIL TRUE LABELS "validation")
endif()
