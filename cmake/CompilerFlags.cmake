# Determinism-relevant flags (MODEL.md §11.5): no fast-math, no FP contraction.
add_library(bw_flags INTERFACE)
if(MSVC)
  target_compile_options(bw_flags INTERFACE /W4 /permissive- /fp:precise /utf-8 /bigobj /wd4100 /wd4244 /wd4267)
  target_compile_definitions(bw_flags INTERFACE _USE_MATH_DEFINES NOMINMAX)
else()
  target_compile_options(bw_flags INTERFACE -Wall -Wextra -Wno-unused-parameter -ffp-contract=off -fno-fast-math)
endif()
