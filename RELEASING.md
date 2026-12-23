# Releases and compatibility

TRICAL follows [Semantic Versioning](https://semver.org), sharing the same
release process as [UKF](https://github.com/sfwa/ukf/blob/master/RELEASING.md)
and [NMPC](https://github.com/sfwa/nmpc/blob/master/RELEASING.md). This file
says what a version number promises, what is and is not covered by that
promise, and how a release is made. [CONTRIBUTING.md](CONTRIBUTING.md) says
what a contributor needs to do. User-facing changes are listed in
[CHANGELOG.md](CHANGELOG.md).

Version numbers start at 2. The earlier UKF-based implementation counts as
version 1; it had no numbered releases and is not maintained.

## The compatibility contract

From `2.0.0`, the maintainers support the interfaces and behaviour listed
here. TRICAL is a compiled C99 library (built as a static archive
`TRICALstatic`, a shared library `TRICAL`, or compiled directly from
`src/TRICAL.c` and `src/fit.c`), with an optional Python `ctypes` wrapper. The
promise is **source compatibility**: C99 or C++ code that compiles and behaves
as documented against one release of a major version compiles and behaves as
documented against every later release of that major version, in a supported
configuration.

There is **no promise of binary/ABI compatibility across releases**:
`sizeof(TRICAL_instance_t)` and its internal layout depend on
`TRICAL_WIDE_TYPE` (`double` vs `float`) and may change in minor or patch
releases. Recompile application code against the matching `include/TRICAL.h`
when upgrading. The shared library sets `SOVERSION` to the major version as a
packaging convention, not as an ABI freeze of `TRICAL_instance_t`'s private
fields. There is also no promise of bitwise-identical calibration estimates
(see [Numerical changes](#numerical-changes)).

### Covered

- **Public C99 API** in [`include/TRICAL.h`](include/TRICAL.h):
  - `TRICAL_init`, `TRICAL_reset`, `TRICAL_begin_session`, `TRICAL_norm_set`,
    `TRICAL_norm_get`, `TRICAL_noise_set`, `TRICAL_noise_get`,
    `TRICAL_noise_estimate_get`, `TRICAL_measurement_count_get`,
    `TRICAL_information_get`, `TRICAL_estimate_update`, `TRICAL_estimate_get`,
    `TRICAL_estimate_get_ext`, and `TRICAL_measurement_calibrate`.
  - Public `TRICAL_instance_t` fields documented for caller access (`state[12]`
    layout: 3 bias entries followed by row-major 3×3 scale error `D`, so
    `calibrated = (I + D)(reading - bias)`).
  - Constants (`TRICAL_STATE_DIM`, `TRICAL_NORM_MIN`, `TRICAL_NORM_MAX`,
    `TRICAL_NUM_MOMENTS`, `TRICAL_NUM_CELLS`) and version macros
    (`TRICAL_VERSION_MAJOR`, `_MINOR`, `_PATCH`, `_PRERELEASE`, `_STRING`,
    `TRICAL_VERSION`).
- **Build switches and resource guarantees:** `TRICAL_WIDE_TYPE` (`double` or
  `float`), `TRICAL_NO_LIBM`, `TRICAL_DISABLE_ASSERTS`; C99 compilation with
  no dynamic allocation, zero static mutable RAM, and no `libm` dependency
  when `TRICAL_NO_LIBM=ON`.
- **Build interface:** CMake targets `TRICAL::TRICALstatic` (`TRICALstatic`)
  and `TRICAL::TRICAL` (`TRICAL` when `TRICAL_BUILD_SHARED=ON`); the installed
  package `find_package(TRICAL)`; and the documented CMake options
  (`TRICAL_WIDE_TYPE`, `TRICAL_NO_LIBM`, `TRICAL_DISABLE_ASSERTS`,
  `TRICAL_WARNINGS_AS_ERRORS`, `TRICAL_BUILD_SHARED`, `TRICAL_BUILD_TESTS`,
  `TRICAL_INSTALL`).
- **Python package** (`python/TRICAL/`): the `TRICAL` Python 3 wrapper and CLI
  (`python -m TRICAL`).
- **Supported configurations**, below.

### Not covered

- Internal fields under `TRICAL_instance_t.priv`, and private headers/helpers
  in `src/fit.h` and `src/linalg.h` (`_trical_*` symbols).
- Binary ABI or struct layout stability across releases.
- Exact calibration outputs to the last bit, flash size, stack usage, and
  benchmark timings. They are measured and checked against CI bounds, not
  promised unchanged.
- Benchmarks and CCS5 project files.
- Configurations outside the supported list.

### Experimental interfaces

None currently. Any interface added as experimental in a future release will
be listed here and marked in `include/TRICAL.h`.

### Supported configurations

What CI tests is what is supported. A newer compiler or configuration is not
supported until CI tests it, and a release notes when one is added.

| | Supported |
| --- | --- |
| Language | C99 (`-std=c99`, C++-includable via `extern "C"`) |
| Wide-sum precision | `TRICAL_WIDE_TYPE=float` (default) and `TRICAL_WIDE_TYPE=double`, with and without `TRICAL_NO_LIBM` |
| Host compilers | GCC and Clang on Ubuntu 24.04 (`x86_64` and `arm64`), Debug and Release, plus GCC ASan+UBSan |
| Embedded target | ARM Cortex-M7 (`arm-none-eabi-gcc`) verified under QEMU (`DIV_0_TRP` and `UNALIGN_TRP`); ESP32-S3 and ESP32-C6 with ESP-IDF v5.4 |
| Python | Python 3 on Ubuntu 24.04 |
| CMake | 3.10 or newer |
| QA & static analysis | `sfwa/qa` v0.3.0: 100% region/line/branch/MC/DC coverage across all 4 configs, strict MISRA-C:2012, bidirectional requirements traceability, DO-332, live status badges, and DAL A scorecard |

Raising a minimum in this table is a major change; adding a compiler or target
is a minor change.

## What each part of the version means

| Release | Policy | Example |
| --- | --- | --- |
| **Patch: `2.0.1`** | Compatible bug fixes and numerical/performance improvements | Fix a corner case in quadric fitting or Wahba alignment; reduce stack usage while preserving documented behaviour |
| **Minor: `2.1.0`** | Compatible features, build options, and deprecations | Add an accessor or optional diagnostic output; support a newer compiler; deprecate an interface that has a replacement |
| **Major: `3.0.0`** | Changes that need downstream adaptation | Change a function signature, the `state[12]` layout, or a default build switch; remove a deprecated interface; raise a supported minimum |

The maintainers classify every change and choose each version.

### Numerical changes

Every change that can move calibration estimates, convergence rate, noise
estimation, or glitch/outlier rejection gets its own entry under **Numerical
changes** in the changelog and release notes, whatever kind of release it is
in. The entry says:

- which configurations (`TRICAL_WIDE_TYPE`, `TRICAL_NO_LIBM`, with or without
  reference field) are affected;
- what the expected effect is and its magnitude;
- the regression evidence (accuracy/robustness tests and benchmarks);
- whether downstream users should replay recorded sensor datasets.

### Deprecation

1. A replacement arrives in a minor release, with migration notes in the
   changelog.
2. The old interface is documented as deprecated and keeps working.
3. It is removed only in the next major release, and no sooner than six
   months after it was first marked deprecated.

### Support

The latest minor release of the current major version gets fixes. A previous
major version gets fixes only for a maintenance window announced in the
release notes of the major release that replaces it; without such an
announcement there is none.

## Cadence and branches

- A patch release follows when useful fixes are ready. A minor release follows
  when new features are ready. A major release follows a compatibility change
  that justifies it, not the calendar.
- `master` holds the next release. Contributions arrive via pull requests on
  short-lived branches. Immediately after a release, `master` stays at the
  released commit until the next change lands; the first pull request after a
  release bumps the version to the next planned version with
  `TRICAL_VERSION_PRERELEASE` set to `"dev"`, so an unreleased build of
  `master` is never mistaken for a release.
- When a fix must ship without what is on `master`, a maintenance branch
  `release/X.Y` is cut from the tag `vX.Y.Z` and the fix is cherry-picked to
  it.

## Release gates

A release candidate or release is made from a commit on which all of these
have passed:

- the full [CI workflow](.github/workflows/ci.yml):
  - `sfwa/qa` pre-qualification gates (100% region/line/branch/MC/DC coverage
    across `default`, `wide-double`, `no-libm`, and `no-libm-double`; strict
    MISRA-C:2012 with zero stale deviations; bidirectional requirements
    traceability; Cortex-M7 QEMU target tests with `DIV_0_TRP` and
    `UNALIGN_TRP`; zero static RAM; zero forbidden symbols; and DAL A
    scorecard with zero missing objectives);
  - GCC ASan+UBSan sanitizer suite;
  - Python module unit tests;
  - the `version` job verifying subdirectory and installed CMake consumer
    builds, `LICENSE` installation, and `setup.py` version consistency.

## Making a release

1. Check the gates above on the commit to release.
2. In one pull request:
   - set the version in [`include/TRICAL.h`](include/TRICAL.h):
     `TRICAL_VERSION_MAJOR`, `_MINOR`, `_PATCH`, `TRICAL_VERSION_PRERELEASE`
     (`"rc.1"` for a candidate, `""` for a release) and `TRICAL_VERSION_STRING`
     to match, and update `"version"` in [`library.json`](library.json),
     `version:` in [`idf_component.yml`](idf_component.yml), and `version:`
     (plus `date-released:` for a release) in [`CITATION.cff`](CITATION.cff)
     to the same string. Both CMake and `setup.py` read the version from this
     header, CMake refuses to configure if the string and numbers disagree,
     and CI checks that the registry manifests and citation metadata agree;
   - rename `## [Unreleased]` in [CHANGELOG.md](CHANGELOG.md) to
     `## [X.Y.Z] - YYYY-MM-DD` (or `X.Y.Z-rc.N`) and start a new empty
     `## [Unreleased]`;
   - check that the README describes this release.
3. After it merges, tag that commit with an annotated tag and push the tag:

   ```sh
   git tag -a vX.Y.Z -m "TRICAL X.Y.Z"
   git push origin vX.Y.Z
   ```

   The tag push runs CI again, including checking that the tag matches
   `TRICAL_VERSION_STRING` and that `CHANGELOG.md` has its section.
4. Create a GitHub Release from the tag. Mark a candidate as a pre-release.
   Curate the release notes from the changelog section, adding numerical
   changes, Cortex-M resource deltas, known limitations, migration guidance,
   and contributors. Publishing a non-prerelease GitHub Release automatically
   runs [`.github/workflows/publish.yml`](.github/workflows/publish.yml) to
   publish `sfwa/trical` to the ESP-IDF Component Registry (OIDC) and
   `sfwa/TRICAL` to the PlatformIO Registry, and triggers Zenodo archiving
   under the permanent Concept DOI (`10.5281/zenodo.25262644`).
5. Leave `master` at the released commit — do not open a standalone `-dev`
   bump PR. Instead, include the bump to the next planned version with
   `TRICAL_VERSION_PRERELEASE "dev"` (updating `include/TRICAL.h`,
   `library.json`, `idf_component.yml`, and `CITATION.cff`, and removing
   `date-released` from `CITATION.cff`) in the first pull request merged after
   the release.

A published tag is never moved, deleted and re-created, or force-pushed. A
mistake in a release is fixed by the next release.

### Release notes template

```markdown
## TRICAL X.Y.Z

One paragraph: what this release is for and who should upgrade.

### Changes
(From CHANGELOG.md.)

### Numerical changes
(Affected configs, expected effect, regression evidence, replay advice. "None" if none.)

### Size and performance
(Flash/stack/timing changes vs previous release, or "Unchanged".)

### Migration
(What a user must change, if anything.)

### Known limitations

### Contributors
Thanks to @... for ...
```

## Using a release

Pin a release by its tag. With CMake `FetchContent`:

```cmake
include(FetchContent)
FetchContent_Declare(TRICAL GIT_REPOSITORY https://github.com/sfwa/TRICAL.git GIT_TAG v2.0.0)
FetchContent_MakeAvailable(TRICAL)
target_link_libraries(my_firmware PRIVATE TRICAL::TRICALstatic)
```

From an installed copy, ask for the major version you were written against:

```cmake
find_package(TRICAL 2.0 REQUIRED CONFIG)
target_link_libraries(my_app PRIVATE TRICAL::TRICALstatic) # or TRICAL::TRICAL
```

As in SemVer, a pre-release (`2.0.0-rc.1`) does not satisfy a request for
`2.0` or `2.0.0`; find the package without a version and inspect
`TRICAL_VERSION_PRERELEASE` to test a release candidate. Because TRICAL is a
compiled C99 library (whose `TRICAL_instance_t` layout also depends on
`TRICAL_WIDE_TYPE`), install separately per target architecture and precision.

In code, `TRICAL_VERSION` is `MAJOR * 10000 + MINOR * 100 + PATCH`, and
`TRICAL_VERSION_STRING` includes any pre-release:

```c
#include "TRICAL.h"
#if TRICAL_VERSION < 20100
/* Before 2.1.0. */
#endif
```
