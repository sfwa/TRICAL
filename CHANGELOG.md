# Changelog

User-facing changes to TRICAL, newest first. Each release has a section named
for its version; [RELEASING.md](RELEASING.md) says what a version promises and
how numerical changes are reported. Changes on `master` that are not yet
released are under **Unreleased**.

Sections within a release: **Added**, **Changed**, **Deprecated**,
**Removed**, **Fixed**, and **Numerical changes** (anything that can move
calibration estimates, convergence, or outlier rejection).

## [Unreleased]

### Added

- Zenodo Concept DOI (`10.5281/zenodo.25262644`) in `CITATION.cff` and live
  Zenodo DOI badge in `README.md`.
- Technical paper describing TRICAL v2 (`paper/trical.pdf` and LaTeX sources in
  `paper/`), linked from `README.md`.

### Changed

- Amended `RELEASING.md` so post-release `-dev` version bumps are folded into
  the first post-release pull request rather than opened as a standalone PR.

## [2.0.0] - 2026-12-16

First stable release of TRICAL version 2, building on `2.0.0-rc.1` with
`float` as the default `TRICAL_WIDE_TYPE`, hardware and fast software
`sqrt`/`rsqrt` paths, embedded registry metadata (ESP-IDF, PlatformIO,
Zephyr), `sfwa/qa` v0.3.0 verification with live status badges, and
`CITATION.cff` metadata.

### Added

- Embedded registry metadata for ESP-IDF (`idf_component.yml`, `Kconfig`, and
  dual-mode `CMakeLists.txt`), PlatformIO (`library.json`), and Zephyr
  (`zephyr/module.yml`, `zephyr/Kconfig`, `zephyr/CMakeLists.txt`), plus
  automated `sfwa/trical` / `sfwa/TRICAL` release publishing
  (`.github/workflows/publish.yml`) ([#17]).
- ESP-IDF v5.4 CI builds (`esp32s3` and `esp32c6`) and `compote` component
  packaging checks, plus CI version synchronization checks for `library.json`,
  `idf_component.yml`, and `CITATION.cff` ([#17], [#18]).
- Live `sfwa/qa` status badges in `README.md` published via GitHub OIDC ([#17]).
- Citation metadata in `CITATION.cff` (CFF 1.2.0) with algorithmic paper
  references and CI version synchronization checks ([#18]).
- Animated 3D magnetometer calibration comparison GIF in `README.md` ([#19]).

### Changed

- Made `TRICAL_WIDE_TYPE=float` the default accumulator and solver precision
  across `include/TRICAL.h`, CMake, ESP-IDF (`CONFIG_TRICAL_WIDE_DOUBLE`), and
  Zephyr (`CONFIG_SFWA_TRICAL_WIDE_DOUBLE`), reducing default
  `sizeof(TRICAL_instance_t)` from 840 B to 568 B. Opt into `double` with
  `-DTRICAL_WIDE_TYPE=double` or the corresponding Kconfig switch ([#20]).
- Added hardware FP square-root fast paths (`TRICAL_HAVE_HW_SQRTF` /
  `TRICAL_HAVE_HW_SQRTD` under `-fno-math-errno` on Arm VFP/FPv4/FPv5,
  AArch64, x86 SSE/SSE2, and RISC-V F/D) to `TRICAL_NO_LIBM=1` builds,
  emitting single hardware instructions with zero `libm` imports or software
  helper overhead ([#20]).
- Replaced the `TRICAL_NO_LIBM` software square-root helpers with a
  two-iteration Heron `_trical_sqrtf` (cold subnormal path, `<= 3 ULP`),
  division-free three-iteration residual-form `_trical_rsqrtf` (`<= 1 ULP`),
  and four-iteration `_trical_sqrtd` (`<= 1 ULP`), and wired `trical_rsqrtf` /
  `trical_rsqrt` into Cholesky, Jacobi eigen, quadric normalisation,
  reference-field normalisation, and inverse iteration ([#20]).
- Upgraded the `sfwa/qa` verification workflow from `v0.2.0` to `v0.3.0` ([#17]).

### Numerical changes

- **Default `TRICAL_WIDE_TYPE=float` and `TRICAL_NO_LIBM` software
  `sqrt`/`rsqrt` helpers** (default builds and `TRICAL_NO_LIBM` software
  fallback builds, with and without reference field): default builds now
  accumulate moments and solve refits in single precision (`float` instead of
  `double`), matching `double` calibration accuracy across typical sensor noise
  levels (`>= 0.1%` of the field norm) while halving running sums every
  131,072 samples. Software `TRICAL_NO_LIBM` helpers maintain `<= 3 ULP`
  (`_trical_sqrtf`, max relative error `2.54e-7`) and `<= 1 ULP`
  (`_trical_rsqrtf`, `7.44e-8`; `_trical_sqrtd`, `2.22e-16`), verified across
  the full unit/robustness suite and ArduPilot magnetometer trace benchmarks.
  Downstream users calibrating ultra-low-noise sensors (`< 0.1%` noise) or
  requiring the 840 B `double` layout should pass `-DTRICAL_WIDE_TYPE=double`.

## [2.0.0-rc.1] - 2026-12-08

The first candidate for `2.0.0`, the first numbered release of TRICAL version 2.

### Changed

- Replaced the version 1 UKF estimator with cell-gated moment accumulation
  and hyper-accurate quadric ellipsoid fitting with outlier/glitch rejection
  and optional Wahba reference alignment ([#12]). Public function signatures
  and the `state[12]` bias/scale layout are unchanged; `TRICAL_instance_t`
  no longer stores `state_covariance` (840 B in `double` mode, 568 B in
  `float` mode).
- Ported the Python `ctypes` module (`python/TRICAL/`) to Python 3 ([#12]).

### Added

- `TRICAL_reset`, `TRICAL_noise_estimate_get`, `TRICAL_NO_LIBM` zero-`libm`
  build option, and support for `NULL` `reference_field` in
  `TRICAL_estimate_update` ([#12], [#13]).
- `sfwa/qa` v0.2.0 pre-qualification suite with 50 traced requirements, 100%
  region/line/branch/MC/DC coverage across all 4 build configurations, strict
  MISRA-C:2012 compliance, Cortex-M7 QEMU verification, and DAL A scorecard
  ([#13]).
- SemVer version macros (`TRICAL_VERSION_*`) in `include/TRICAL.h`, CMake
  package install rules (`find_package(TRICAL)`), consumer tests, synced
  `setup.py` PEP 440 versioning, and tag-checked release workflow
  (`RELEASING.md`, `CONTRIBUTING.md`).

[#12]: https://github.com/sfwa/TRICAL/pull/12
[#13]: https://github.com/sfwa/TRICAL/pull/13
[#17]: https://github.com/sfwa/TRICAL/pull/17
[#18]: https://github.com/sfwa/TRICAL/pull/18
[#19]: https://github.com/sfwa/TRICAL/pull/19
[#20]: https://github.com/sfwa/TRICAL/pull/20
