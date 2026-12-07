# Vendored: PFFFT

- Upstream: https://github.com/marton78/pffft
- Pinned commit: `5a6b4b428b411959e83c0aa20866a972f851a713`
- License: BSD-style, see `LICENSE.txt` (copied from upstream)
- Used by: `bw_pffft`, a static C library built by `dsp/CMakeLists.txt`

## What is vendored

Each file below is a byte-identical copy of the file at the pinned commit. The copies were checked one by one against `git show` of that commit.

- `LICENSE.txt`
- `include/pffft/pffft.h`, `include/pffft/pffft_types.h`, `include/pffft/pffft_double.h`. `pffft_double.h` is vendored because `src/pffft_common.c` includes it unconditionally. The double-precision code it declares is not compiled.
- `src/pffft.c`, `src/pffft_common.c`
- `src/pffft_names.h`, `src/pffft_precision_impl.h`, `src/pffft_priv_impl.h`, `src/pffft_tuning.h`
- `src/pf_cpu_features.h`, `src/cpu_features/{arm32,ppc,rv64,x86}.h`
- Float SIMD back ends in `src/simd/`: `pf_float.h`, `pf_sse1_float.h`, `pf_fma_x86.h`, `pf_neon_float.h`, `pf_altivec_float.h`, `pf_helium_float.h`, `pf_rvv_float.h`, `pf_rvv_impl.h`, `pf_wasm_float.h`, `pf_scalar_float.h`, `pf_scalar_impl.h`

## What is not vendored

- Double precision: `src/pffft_double.c` and `src/simd/pf_*_double.h`. Boxwright uses single precision only, which is also upstream's float-only recipe.
- Runtime dispatch: `src/pffft_dispatch*.{c,h}` and `src/variants/`. This build selects one SIMD back end at compile time.
- Upstream's `cmake/` helpers, tests, benchmarks, examples, CI files and documentation.
- Other upstream modules: `src/pfdsp_*`, `src/pf_cic.cpp`, `src/pf_mixer.cpp`, `src/pf_carrier.cpp`, `src/pffastconv.c`, `src/fftpack.c`, and the headers under `include/pffft/` other than the three listed above.
- The comparison FFT libraries kept beside it upstream: `kissfft`, `pocketfft`, `ooura`, `greenffts`. `pocketfft` in particular is not linked, because it allocates and must stay off the audio path.

## Build settings (`dsp/CMakeLists.txt`)

- `bw_pffft` builds `src/pffft.c` and `src/pffft_common.c` as C11 (`C_STANDARD 11`, GNU extensions on by default), with `PFFFT_COMMON_NO_DOUBLE` defined privately. This is upstream's float-only recipe. Without that define, `pffft_common.c` references the double entry points and linking fails.
- `-ffp-contract=off` on GCC and Clang, so that no FMA is contracted (ARCHITECTURE §6). MSVC uses `/fp:precise`, which does not contract.
- `bw_flags` (`cmake/CompilerFlags.cmake`) is linked privately. On GCC and Clang it adds `-Wall -Wextra -Wno-unused-parameter -ffp-contract=off -fno-fast-math`. On MSVC it adds `/W4 /permissive- /fp:precise /utf-8 /bigobj /wd4100 /wd4244 /wd4267` and `_USE_MATH_DEFINES`, as upstream does for its own PFFFT target.
- `BW_DSP_PFFFT_SIMD=ON` (default) enables the SIMD kernels. `OFF` defines `PFFFT_SIMD_DISABLE` and selects the scalar path.

## Warning checks

Each file was compiled by hand with the build's flags (`-std=gnu11 -ffp-contract=off -DPFFFT_COMMON_NO_DOUBLE`, plus `-DPFFFT_SIMD_DISABLE` for the scalar variant) and the `bw_flags` warning set.

- GCC 16.2.1, `-O0`, `-O1`, `-O2` and `-O3`, both variants, `pffft.c` and `pffft_common.c`: zero warnings under `-Wall -Wextra -Wno-unused-parameter`.
- GCC 16.2.1, `-O2`, with `-pedantic` added (upstream's flag on GCC and Clang, not part of `bw_flags`): zero warnings.
- clang 23.1.5, `-O2`, same flags: zero warnings.
- Without `-Wno-unused-parameter`, at `-O3`, the scalar variant gives one `-Wunused-parameter` in `pffft_priv_impl.h`. The SIMD variant gives none.
- Not checked: MSVC. This environment has no MSVC, so the `/W4` set on the vendored code is unverified.

## Operations used

`pffft_new_setup(N, PFFFT_REAL)`, `pffft_transform` (forward and backward, unscaled), `pffft_zconvolve_accumulate` (scaling 1/N), `pffft_aligned_malloc` and `pffft_aligned_free`, `pffft_destroy_setup`. The work areas are supplied by the caller, so `process()` performs no allocation.

## Updating

Re-vendor by copying the same file list from the new commit and updating the hash above. Then repeat the byte comparison and the warning checks. Keeping the file-for-file correspondence means a diff against upstream stays empty.
