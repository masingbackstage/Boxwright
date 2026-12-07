# Third-party components

| Component | Version | Licence | Use |
|---|---|---|---|
| JUCE | 8.0.x | AGPLv3 (as used here) | plugin wrapper |
| VST3 SDK (via JUCE) | 3.8 | MIT | plugin format |
| pocketfft (C++ header) | cpp branch | BSD-3-Clause (`third_party/pocketfft/LICENSE.md`) | FFTs |
| PFFFT (marton78) | commit 5a6b4b4 | BSD-like FFTPACK licence (`third_party/pffft/LICENSE.txt`) | dsp convolver FFT (float, SIMD) |
| Eigen | 3.4.0 | MPL-2.0 | dense linear algebra / eigen-solves |
| nlohmann/json | 3.11.3 | MIT | config & presets |
| Catch2 | 3.9.1 | BSL-1.0 | tests |
| CLI11 | 2.4.2 | BSD-3-Clause | cabgen CLI |
| Microsoft WebView2 SDK (Windows, static loader) | 1.0.3967.48 | BSD-3-Clause | WebView on Windows |
| Three.js | 0.170.0 (`three.module.min.js`, `OrbitControls.js`) | MIT | 3D view (`plugin/web/vendor/three/`) |
