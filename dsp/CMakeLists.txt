# Zero-latency partitioned convolver + crossfading IR slots (ARCHITECTURE.md §4.3). No JUCE.
# PFFFT (float real FFT) is vendored in third_party/pffft, see third_party/pffft/VENDORED.md. pocketfft is not
# linked: it allocates internally and must stay off the audio path.

option(BW_DSP_PFFFT_SIMD "Build PFFFT with its SIMD kernels (SSE on x86-64). OFF selects the scalar fallback." ON)

set(BW_PFFFT_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/../third_party/pffft)

# Single precision only, as in upstream's float-only recipe (CMakeLists.txt there): pffft_double.c is not built and
# PFFFT_COMMON_NO_DOUBLE leaves the double wrappers out of pffft_common.c.
add_library(bw_pffft STATIC
  ${BW_PFFFT_ROOT}/src/pffft.c
  ${BW_PFFFT_ROOT}/src/pffft_common.c)
target_compile_definitions(bw_pffft PRIVATE PFFFT_COMMON_NO_DOUBLE)
# Static library: without PFFFT_STATIC_DEFINE the header declares the API __declspec(dllimport) on Windows.
target_compile_definitions(bw_pffft PUBLIC PFFFT_STATIC_DEFINE)
# Vendored code: MSVC /W4 flags upstream constant conditions (C4127); not ours to change.
target_compile_options(bw_pffft PRIVATE $<$<C_COMPILER_ID:MSVC>:/wd4127>)
target_include_directories(bw_pffft
  PUBLIC  ${BW_PFFFT_ROOT}/include/pffft
  PRIVATE ${BW_PFFFT_ROOT}/src)
# C11: MSVC has no C99 switch, and CMake maps C11 to /std:c11 there.
set_target_properties(bw_pffft PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON)
# Determinism (ARCHITECTURE §6): no FMA contraction. MSVC uses /fp:precise, which already does not contract.
target_compile_options(bw_pffft PRIVATE $<$<NOT:$<C_COMPILER_ID:MSVC>>:-ffp-contract=off>)
# The project warning set from cmake/CompilerFlags.cmake: -Wall -Wextra on GCC and Clang, /W4 on MSVC. It also defines
# _USE_MATH_DEFINES on MSVC, as upstream does for its own PFFFT target. The SIMD and the scalar build are both
# warning-free under GCC and Clang (third_party/pffft/VENDORED.md has the measurements).
target_link_libraries(bw_pffft PRIVATE bw_flags)
if(NOT BW_DSP_PFFFT_SIMD)
  target_compile_definitions(bw_pffft PRIVATE PFFFT_SIMD_DISABLE)
endif()
if(UNIX)
  target_link_libraries(bw_pffft PRIVATE m)
endif()

file(GLOB _src CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
add_library(bw_dsp STATIC ${_src})
target_include_directories(bw_dsp PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(bw_dsp PRIVATE bw_pffft bw_flags)
target_compile_features(bw_dsp PUBLIC cxx_std_20)

if(BW_BUILD_TESTS)
  include(Catch)
  file(GLOB _tests CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
  if(_tests)
    find_package(Threads REQUIRED)
    add_executable(bw_dsp_tests ${_tests})
    target_link_libraries(bw_dsp_tests PRIVATE bw_dsp bw_flags Catch2::Catch2WithMain Threads::Threads)
    catch_discover_tests(bw_dsp_tests DISCOVERY_MODE PRE_TEST)
  endif()
endif()
