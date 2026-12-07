# Rules for implementation agents

You are implementing one bounded module of Boxwright, a physics-based guitar-cabinet impulse-response generator. Read these first:

1. `MODEL.md` — the sections named in your task are the specification. Equations there are normative.
2. `ARCHITECTURE.md` — layout and layering.
3. The interface header(s) for your module under `core/include/boxwright/...` — **the signatures are fixed**. Implement them. If a signature is genuinely wrong or insufficient, make the smallest *additive* change (new overload / new field with a default), and explain it in your final report.

## Hard rules

- **No faked physics.** Never shape a response with an EQ/filter/curve keyed on size, type or mounting; never interpolate pre-recorded data; never add fudge factors to pass a test. If an approximation breaks down, say so in a comment that cites the MODEL.md section, and implement the next model up.
- **Never loosen a test tolerance** given in MODEL.md §16 or in your task to make a test pass. If the physics disagrees with the test, stop and report the discrepancy with numbers.
- **SI units** internally. Time convention `e^{+jωt}`, outgoing wave `e^{-jkR}/R`.
- Every physical constant goes in `core/include/boxwright/physics/constants.hpp` (or `materials.hpp`) with unit and source.
- **Determinism:** no `-ffast-math`, no threading inside your module, no unordered containers in numeric paths, no `rand()` (use fixed seeds if ever needed).
- **Only touch the files you own** (listed in your task) plus new test files in `core/tests/<module>/`. Don't edit other modules, the top-level CMake files, or CI.
- Code style: C++20, `namespace bw::<module>`, `#pragma once`, comments explain *why* and cite `MODEL §x.y`. No exceptions in per-frequency inner loops.
- Tests use Catch2 v3 (`#include <catch2/catch_test_macros.hpp>`). **Test names and tags must be pure ASCII** (ctest passes them on the Windows command line, where ω, ρ, ², § … are mangled and the test then matches nothing). Tag tests with the module name, e.g. `[cavity]`. Validation tests from MODEL §16 are tagged `[validation][testN]`.

## Build & test

```bash
cmake --preset release            # first configure downloads deps (~1–2 min)
cmake --build --preset release -j16
ctest --preset release -R <your-tag-or-name>
./build/release/core/bw_core_tests "[cavity]"   # run tagged Catch2 tests directly
```

All existing tests must still pass. Builds must be warning-clean with gcc and must also compile with MSVC (avoid GCC-only extensions, VLAs, `__builtin_*`; use `std::numbers`, include what you use).

## Finishing

1. Commit your work on your branch with clear messages (end each commit message with the line `Co-Authored-By: Claude Haiku 5.5 <noreply@anthropic.com>`). Do not push, do not merge, do not open PRs.
2. Final report (your last message): what you implemented, which MODEL sections, test names and results (paste the ctest summary), any deviations from MODEL.md or interface changes, open issues. Be factual: if something fails or was skipped, say so.
