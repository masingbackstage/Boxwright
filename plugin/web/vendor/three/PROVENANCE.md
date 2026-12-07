# Vendored: Three.js 0.170.0

| File | From the package | Change |
|---|---|---|
| `three.module.min.js` | `build/three.module.min.js` | none (byte-identical) |
| `OrbitControls.js` | `examples/jsm/controls/OrbitControls.js` | the import specifier `'three'` becomes `'./three.module.min.js'`, and a two-line header comment is added. No other line differs. |
| `LICENSE` | `LICENSE` | none (MIT) |

- Package: `three@0.170.0` from the npm registry, <https://registry.npmjs.org/three/-/three-0.170.0.tgz>
- Integrity: `sha512-FQK+LEpYc0fBD+J8g6oSEyyNzjp+Q7Ks1C568WWaoMRLW+TkNNWmenWeGgJjV105Gd+p/2ql1ZcjYvNiPZBhuQ==`. The sha512 of the downloaded `pkg.tgz` matches the `integrity` field in the npm registry metadata saved beside it as `meta.json`.
- Checked on 2026-12-07: `three.module.min.js` and `LICENSE` are byte-identical to the package files. `OrbitControls.js` differs from its package file only in the two header lines and the import line listed above (checked with `diff`).
- Why 0.170.0: it ships a self-contained `build/three.module.min.js`. Version 0.187.0, which was also checked, does not, so using it would need an import map or a bundler. The UI uses neither.
- Licence: MIT (see `LICENSE`).
