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

- Embedded registry metadata for ESP-IDF (`idf_component.yml`, `Kconfig`, and
  dual-mode `CMakeLists.txt`), PlatformIO (`library.json`), and Zephyr
  (`zephyr/module.yml`, `zephyr/Kconfig`, `zephyr/CMakeLists.txt`), plus
  automated `sfwa/trical` / `sfwa/TRICAL` release publishing
  (`.github/workflows/publish.yml`).
- ESP-IDF v5.4 CI builds (`esp32s3` and `esp32c6`) and `compote` component
  packaging checks, plus CI version synchronization checks for `library.json`
  and `idf_component.yml`.
- Live `sfwa/qa` status badges in `README.md` published via GitHub OIDC.
- Citation metadata in `CITATION.cff` (CFF 1.2.0) with algorithmic paper
  references and CI version synchronization checks.

### Changed

- Upgraded the `sfwa/qa` verification workflow from `v0.2.0` to `v0.3.0`.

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
