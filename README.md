# TRICAL

[![sfwa/qa](https://sfwa-qa.e76.ch/v1/sfwa/TRICAL/qa.svg)](https://github.com/sfwa/qa)
[![MC/DC](https://sfwa-qa.e76.ch/v1/sfwa/TRICAL/mcdc.svg)](https://sfwa-qa.e76.ch/sfwa/TRICAL)
[![Traceability](https://sfwa-qa.e76.ch/v1/sfwa/TRICAL/trace.svg)](https://sfwa-qa.e76.ch/sfwa/TRICAL)
[![RAM](https://sfwa-qa.e76.ch/v1/sfwa/TRICAL/ram.svg)](https://sfwa-qa.e76.ch/sfwa/TRICAL)
[![Stack](https://sfwa-qa.e76.ch/v1/sfwa/TRICAL/stack.svg)](https://sfwa-qa.e76.ch/sfwa/TRICAL)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25262644-007ec6)](https://doi.org/10.5281/zenodo.25262644)

TRICAL is a real-time scale, bias, and alignment calibration library for
tri-axial field sensors such as magnetometers and accelerometers.

It is written in ISO C99 with zero dynamic memory allocation, zero static RAM,
less than 1 KiB of caller-owned state, single-precision arithmetic on the
per-sample path, and an optional `libm`-free build (`TRICAL_NO_LIBM=ON`).

For the full mathematical formulation, ablation studies, and Cortex-M4F/M7
benchmarks, see the [TRICAL technical paper (PDF)](paper/trical.pdf)
([LaTeX source](paper/trical.tex)) and the interactive guide at
[e76.ch/sfwa-trical](https://e76.ch/sfwa-trical/).

## Integration

**CMake `FetchContent`** (or [`CPM.cmake`](https://github.com/cpm-cmake/CPM.cmake): `CPMAddPackage("gh:sfwa/TRICAL@2.0.0")`):

```cmake
include(FetchContent)
FetchContent_Declare(TRICAL GIT_REPOSITORY https://github.com/sfwa/TRICAL.git GIT_TAG v2.0.0)
FetchContent_MakeAvailable(TRICAL)
target_link_libraries(my_firmware PRIVATE TRICAL::TRICALstatic)
```

**ESP-IDF** (`idf_component.yml` / `Kconfig` included):

```sh
idf.py add-dependency "sfwa/trical"
```

**PlatformIO** (`library.json` included):

```ini
lib_deps = sfwa/TRICAL
```

**Zephyr** (`zephyr/module.yml` + `Kconfig` included — add to `west.yml` and enable `CONFIG_SFWA_TRICAL=y`):

```yaml
- name: sfwa_trical
  url: https://github.com/sfwa/TRICAL.git
  revision: v2.0.0
```

**Zero-dependency file copy:** copy `include/TRICAL.h`, `src/TRICAL.c`, `src/fit.c`, `src/fit.h`, and `src/linalg.h` into your project and compile as C99 (add `-DTRICAL_NO_LIBM=1` to drop `<math.h>`/`-lm`).

## Comparison

![3D comparison of TRICAL and other magnetometer calibration libraries across clean 3D tumble, 45° cold-start cap, and 2% glitch scenarios](docs/comparison.gif)

*100 Hz stream (`B = 50 µT`, `b = [18, -12, 9] µT`): raw samples (grey), TRICAL `f32` calibrated ellipsoid (blue), current calibrated vectors from each solver, and 3D vector RMS error against the 5% pass threshold. An interactive WebAssembly comparison is available at [e76.ch/sfwa-trical](https://e76.ch/sfwa-trical/).*

Arm Cortex-M4F (`fpv4-sp-d16`, `-mfloat-abi=hard`, GCC 14.3): linked Flash
(`-Os`, `--gc-sections`) and persistent/peak-heap RAM; zero-wait-state TRM
cycle times at 168 MHz (`-O2`, QEMU `mps2-an386`); and median 3D vector RMS
error across 5 magnitude-only scenarios (clean 3D tumble, 5% noise, 3.9×
hard-iron bias, 45° cold-start cap, and 2% 150–400 µT glitches; 10 seeds each,
`N = 2000`, _B_ = 50 µT).

| Library | M4F size (Flash / RAM) | Calibrate (full fit) | Update (per sample) | 3D error (median, pass < 5%) |
|---|---:|---:|---:|---:|
| **TRICAL v2 (`float`)** | 11.1 KiB / 0.6 KiB | 0.11 ms | 20 µs | 0.15% (5/5) |
| **TRICAL v2 (`double`)** | 18.3 KiB / 0.8 KiB | 1.99 ms | 306 µs | 0.15% (5/5) |
| TRICAL v1 (UKF)\* | 1.0 KiB / 0.6 KiB | — | 378 µs | 3.84% (3/5) |
| [NXP Sensor Fusion v7.2](https://github.com/BjarneBitscrambler/OrientationSensorFusion-ESP) | 6.5 KiB / 4.9 KiB | 2.80 ms | 18 µs | 3.34% (3/5) |
| [ArduPilot `CompassCalibrator`](https://github.com/ArduPilot/ardupilot) | 8.8 KiB / 4.8 KiB† | 224 ms | — (one-shot) | 1.59% (3/5) |
| [Magneto 1.4](https://github.com/jremington/AltIMU-AHRS) | 10.6 KiB / 157 KiB† | 113 ms | — (batch) | 0.82% (3/5) |
| [Magnetometer-calibration](https://github.com/michal34512/Magnetometer-calibration) | 8.9 KiB / 204 KiB† | 291 ms | — (batch) | 0.69% (3/5) |

Per-sample update is averaged over the 2,000-sample 3D tumble (TRICAL v2 refits
every 8 novel samples, ~250 fits total, and drops to 1.4 µs at rest; NXP v7.2
runs 3 fits over the same stream and takes 2.2 µs at rest). TRICAL v2's times
are from [`mcu-bench`](https://github.com/sfwa/mcu-bench); release 2.0.0, which
the paper measures, takes 1.5–2 times as long per fit and per update. Applying a
calibration takes 0.44 µs (74 cycles) for TRICAL v2, 0.46 µs for v1, 0.60 µs
for NXP, and 10.6 µs for `Magnetometer-calibration`. `TRICAL_NO_LIBM=ON` adds
0 B Flash and 0 cycles on hardware-FPU targets built with `-fno-math-errno`
(lowering directly to `vsqrt.f32`/`vsqrt.f64`), or ~0.35 KiB (`float`) /
~0.4 KiB (`double`) Flash with pure-C99 `heron2` + `_trical_rsqrtf` /
4-iteration `_trical_sqrtd` when hardware `sqrt` is unavailable. With a 5°-noisy
reference direction and 15° sensor misalignment, TRICAL v2 reaches 0.31% 3D
error versus 21.3% for magnitude-only solvers.

\* TRICAL v1 requires unit-scaled inputs and an external reference direction on
every update (it diverges at raw 50 µT scale and cannot run magnitude-only).  
† Includes measured peak dynamic heap (`calloc`/`malloc`/`new[]`) for `N = 2000`
(`4.5 KiB` for ArduPilot's 300-sample buffer and `9×9` matrix inverse; `157 KiB`
and `204 KiB` for batch design matrices).

## Overview

TRICAL is configured with an expected field norm (defaulting to `1.0f`), such
as the local geomagnetic field magnitude _B_ from the WMM for a magnetometer or
standard gravity for an accelerometer.

Input is a sequence of raw 3-vector sensor readings in the same units as the
field norm. TRICAL estimates a 3-vector bias `b` and a 3×3 scale error matrix
`D` (row-major) such that a calibrated reading is:

```
calibrated = (I + D)(reading - b)
```

For a magnetometer, these parameters correct hard-iron and soft-iron
distortion, bias, scale error, non-orthogonality, and (when a reference field
direction is supplied) sensor-to-body misalignment. For an accelerometer, they
correct bias, scale error, non-orthogonality, and misalignment.

### Algorithm

Readings from a sensor rotated through a constant-magnitude field lie on an
ellipsoid. TRICAL fits that ellipsoid incrementally:

* Each accepted reading adds to 35 running sums (the fourth-order monomials of
  the normalised readings). Because the sums are order-independent and do not
  depend on the current estimate, early readings carry the same weight as late
  ones and there is no linearisation around a prior state.
* When the sensor moves into a new spatial cell, TRICAL solves a 10×10
  symmetric eigenproblem with Taubin's normalisation, Kanatani's hyper-accurate
  correction, and renormalisation iteration to remove noise-induced bias.
* Along directions weakly constrained by the collected readings, a prior holds
  the scale factors (and, for small offsets, the bias) near the initial
  estimate. Its weight scales with the estimated measurement noise and tightens
  when the data remain consistent with the initial ellipsoid.
* An ellipsoid fixes the calibration only up to a rotation. Without a reference
  field, the scale matrix is constrained to be symmetric. When an expected
  field direction is supplied, TRICAL solves Wahba's problem in closed form
  from 12 additional running cross-sums to recover the alignment rotation.

Mathematical details and references are documented in `src/fit.c`.

## Usage

Include `TRICAL.h`, allocate a `TRICAL_instance_t`, initialize it with
`TRICAL_init`, and configure the field norm and initial noise estimate. Pass
raw sensor readings (and optionally the expected field direction, or `NULL`) to
`TRICAL_estimate_update`, and apply the current calibration to readings with
`TRICAL_measurement_calibrate`.

```c
#include <stddef.h>
#include "TRICAL.h"

static TRICAL_instance_t cal;

void sensor_cal_init(void) {
    TRICAL_init(&cal);
    TRICAL_norm_set(&cal, 60.0f);
    TRICAL_noise_set(&cal, 1.5f);
}

void sensor_cal_step(const float raw[3], const float expected_field[3],
                     float calibrated[3]) {
    TRICAL_estimate_update(&cal, raw, expected_field);
    TRICAL_measurement_calibrate(&cal, raw, calibrated);
}
```

### Public API

| Function | Description |
|---|---|
| `TRICAL_init(inst)` | Zeroes state and sets defaults (`field_norm = 1.0f`, `measurement_noise = 1e-6f`). |
| `TRICAL_reset(inst)` | Clears learned sums and resets bias/scale to identity; preserves norm, noise setting, and count. |
| `TRICAL_begin_session(inst)` | Resumes the same sensor and fit after a gap in the readings; keeps everything learned. |
| `TRICAL_norm_set(inst, norm)` | Sets expected field magnitude in `[1e-12f, 1e12f]`; rescales any existing estimate. |
| `TRICAL_norm_get(inst)` | Returns the configured field norm. |
| `TRICAL_noise_set(inst, noise)` | Sets the initial assumed measurement noise standard deviation (`noise > 0`). |
| `TRICAL_noise_get(inst)` | Returns the configured initial noise setting. |
| `TRICAL_noise_estimate_get(inst)` | Returns the RMS residual distance of readings from the fitted ellipsoid (`0.0f` until estimated). |
| `TRICAL_measurement_count_get(inst)` | Returns the count of valid (finite) measurements supplied to `TRICAL_estimate_update`. |
| `TRICAL_information_get(inst, linearization, information, admitted)` | Computes how well the readings used so far constrain the bias and symmetric scale, as a packed 9×9 matrix. Returns `1` on success, `0` otherwise. |
| `TRICAL_estimate_update(inst, raw, ref)` | Incorporates a raw reading and optional reference direction (`NULL` or `raw` if unavailable). |
| `TRICAL_estimate_get(inst, bias, scale)` | Copies the 3-vector bias and 3×3 row-major scale error matrix `D`. |
| `TRICAL_estimate_get_ext(inst, bias, scale, bias_var, scale_var)` | Same as `TRICAL_estimate_get`, plus approximate parameter variances. |
| `TRICAL_measurement_calibrate(inst, raw, out)` | Computes `(I + D)(raw - b)`. `raw` and `out` may alias. |

Do not pass calibrated readings from `TRICAL_measurement_calibrate` back into
`TRICAL_estimate_update`; the estimator requires raw sensor readings.

### Operational behaviour

**Cell gating and refit cadence.** Readings are grouped into spatial cells
roughly 10% of the field norm across (widened proportionally when measurement
noise is high). TRICAL uses at most 64 readings per cell, remembers the 4 most
recently visited cells, and triggers a refit when the sensor moves to a new
cell (at most once every 8 used readings once past the initial warm-up). A
stationary sensor therefore adds minimal CPU load and cannot dominate the fit.

**Partial coverage and reference directions.** When the sensor rotates about a
single axis, readings lie on a ring that constrains only a subset of
parameters. Calibrated magnitudes remain accurate along visited orientations
while unconstrained axes stay near the initial estimate until new orientations
are observed. The optional `reference_field` argument affects only the
rotational component of the scale matrix; only its direction is used, and
zero-mean per-sample errors average out over time.

**Saving, restoring, and resetting state.** `instance.state` (12 floats: bias
`state[0..2]`, followed by row-major `D` in `state[3..11]`) may be copied out
for persistence and written back at any time, including before the first
update. TRICAL detects caller writes to `state` and restarts estimation using
the written calibration as its prior; non-finite or singular matrices are
rejected and the previous valid state is restored. Call `TRICAL_reset` if the
sensor environment changes permanently.

**Units and dynamic field norms.** Raw readings should be within roughly
0.25× to 6× of `field_norm` after bias removal. For raw ADC counts in a
different scale (for example, 1500 counts per field unit), initialize the
diagonal of `state` after `TRICAL_init` and before the first update:

```c
cal.state[3] = cal.state[7] = cal.state[11] = (1.0f / 1500.0f) - 1.0f;
```

Because `D` stores `scale - I` in single precision, very small scale factors
lose relative precision; in that case, express `field_norm` in sensor units
instead. `TRICAL_norm_set` may be called at any time, including per reading
when tracking a spatial field model.

**Diagnostics.** `TRICAL_noise_estimate_get` reports the RMS distance of
measurements from the fitted ellipsoid in measurement units. Values well above
the sensor's intrinsic noise indicate time-varying interference or a changing
ambient field. `TRICAL_estimate_get_ext` computes approximate parameter
variances via a 10×10 Cholesky factorisation and analytic derivatives. That
takes about 1.5 times as long as a refit on a Cortex-M; call it at telemetry
rates, outside fast sensor loops.

`TRICAL_information_get` takes about as long. It shows what the readings used so
far say about the bias and the symmetric part of the scale, without the prior.
The small eigenvalues of its 9×9 matrix belong to combinations of parameters
that the readings barely constrain: four of the nine after a rotation about a
single axis, for example, and none after a full tumble. The matrix describes
geometry only, not noise; `TRICAL.h` defines the parameters and their order.

**Outlier and glitch rejection.** `TRICAL_estimate_update` ignores:

* non-finite measurements;
* readings far outside the plausible range around the running mean;
* once an estimate exists, readings whose calibrated norm deviates from
  `field_norm` by more than `max(25%, 8 * noise)`, unless 64 consecutive
  readings arrive from distinct locations (indicating the estimate itself is
  stale);
* single-sample glitches that jump out of the current cell and immediately
  return (a reading that leaves the current cell is held as a candidate until
  the next sample confirms motion).

Sustained multi-location out-of-range runs (256 samples) automatically restart
estimation around the new readings while retaining the existing scale factors.

After a gap in the readings, call `TRICAL_begin_session`. It drops a reading that
is being held and ends any run of rejected ones, so that readings from before
and after the gap do not confirm one another.

## Build instructions

Requires CMake 3.10 or newer, or compile `src/TRICAL.c` and `src/fit.c`
directly as C99 with `include` and `src` on the include path.

```sh
cmake -S . -B build
cmake --build build
```

### Build options

| Option | Default | Description |
|---|---|---|
| `TRICAL_WIDE_TYPE` | `float` | Type used for the 35 running moments, 12 cross-sums, and eigenproblem (`float` or `double`). |
| `TRICAL_NO_LIBM` | `OFF` | Disables `<math.h>` and `-lm`; uses hardware FP sqrt builtins under `-fno-math-errno` where available, or built-in IEEE-754 software helpers (`_trical_sqrtf` / `_trical_rsqrtf` / `_trical_sqrtd`). |
| `TRICAL_BUILD_SHARED` | `ON` (`OFF` when cross-compiling) | Builds `libTRICAL.so` / `TRICAL.dll`. |
| `TRICAL_BUILD_TESTS` | `ON` (`OFF` when cross-compiling) | Builds `unittest`, `test_target_baremetal`, and `benchmark`. |
| `TRICAL_DISABLE_ASSERTS` | `OFF` | Defines `NDEBUG` to compile out `assert()` preconditions while keeping runtime guards active. |
| `TRICAL_WARNINGS_AS_ERRORS` | `OFF` | Adds `-Werror` on GCC/Clang. |

**Double-precision accumulators (`-DTRICAL_WIDE_TYPE=double`).** The per-sample
hot path is always single precision; `float` is used by default for the
running sums and periodic refits. All translation units sharing a
`TRICAL_instance_t` must use the same `TRICAL_WIDE_TYPE`. In the default
`float` mode, accuracy matches `double` across typical sensor noise levels
(>= 0.1% of the field norm), the running sums are halved every 131,072 used
readings to prevent significand saturation, and weakly constrained directions
hold to within a few percent. Opt into `-DTRICAL_WIDE_TYPE=double` when
calibrating ultra-low-noise sensors (< 0.1% noise) or resolving noise estimates
below ~0.1%.

**`libm`-free builds (`-DTRICAL_NO_LIBM=ON` / `-DTRICAL_NO_LIBM=1`).** Removes
all `<math.h>` includes and `-lm` link dependencies. On targets with hardware
FP square-root instructions compiled with `-fno-math-errno` (such as
Cortex-M4F `fpv4-sp-d16`, Cortex-M7 `fpv5-d16`, AArch64, x86 SSE/SSE2, and
RISC-V F/D), `trical_sqrtf`/`trical_sqrt` lower directly to single-instruction
hardware builtins (`__builtin_sqrtf`/`__builtin_sqrt`) with zero software
helper overhead and zero `libm` calls. On FPU-less targets (such as Cortex-M0+)
or builds without `-fno-math-errno`, TRICAL falls back to pure ISO C99
IEEE-754 software helpers (`_trical_sqrtf` two-iteration Heron, division-free
`_trical_rsqrtf`, and four-iteration `_trical_sqrtd`, handling zero,
negative/NaN, `+Inf`, and positive subnormals).

```sh
# libm-free default (float) static build
cmake -S . -B build-nolibm \
  -DTRICAL_NO_LIBM=ON \
  -DTRICAL_DISABLE_ASSERTS=ON \
  -DTRICAL_BUILD_SHARED=OFF
cmake --build build-nolibm --target TRICALstatic
```

## Footprint and benchmarks

### Instance and static memory

| Configuration | `sizeof(TRICAL_instance_t)` | Static RAM (`.data` + `.bss`) |
|---|---|---|
| `default` (`TRICAL_WIDE_TYPE=float`) | 568 B | 0 B |
| `TRICAL_WIDE_TYPE=double` | 840 B | 0 B |

Sizes are identical on x86-64 and 32-bit Arm Cortex-M. `TRICAL_NO_LIBM` does
not change struct layout or ABI.

### Arm Cortex-M code size and static stack

Measured with Arm GNU Toolchain 14.3.1 (`-std=c99 -DNDEBUG`, plus
`-fno-math-errno` for `libm` builds). Stack figures are static worst-case
call-chain bounds from `-fstack-usage -fcallgraph-info=su`, including
conservative 16 B leaf bounds for `memcpy`, `memset`, and `memcmp`.
`TRICAL_measurement_calibrate` uses 0 B stack on Cortex-M4F/M7 and 32 B on
Cortex-M0+; `TRICAL_information_get` uses at most 544 B.

| Target & flags | Config | Flash (`.text` + `.rodata`) | `estimate_update` stack | `estimate_get_ext` stack | `norm_set` stack | `libm` calls |
|---|---|---:|---:|---:|---:|---|
| Cortex-M7 (`fpv5-d16`, `-Os`) | `double` | 14,332 B | 2,384 B | 2,256 B | 880 B | none |
| Cortex-M7 (`fpv5-d16`, `-Os`) | `double`, `NO_LIBM` | 14,932 B | 2,428 B | 2,256 B | 924 B | none |
| Cortex-M7 (`fpv5-d16`, `-Os`) | `float` | 13,536 B | 1,328 B | 1,232 B | 528 B | none |
| Cortex-M7 (`fpv5-d16`, `-Os`) | `float`, `NO_LIBM` | 13,864 B | 1,352 B | 1,232 B | 552 B | none |
| Cortex-M7 (`fpv5-d16`, `-O2`) | `double` | 16,508 B | 2,376 B | 2,272 B | 1,000 B | none |
| Cortex-M7 (`fpv5-d16`, `-O2`) | `double`, `NO_LIBM` | 17,148 B | 2,440 B | 2,272 B | 1,064 B | none |
| Cortex-M7 (`fpv5-d16`, `-O2`) | `float` | 16,496 B | 1,320 B | 1,256 B | 584 B | none |
| Cortex-M7 (`fpv5-d16`, `-O2`) | `float`, `NO_LIBM` | 16,828 B | 1,344 B | 1,256 B | 608 B | none |
| Cortex-M4F (`fpv4-sp-d16`, `-Os`) | `double` | 21,636 B | 2,616 B | 2,488 B | 1,096 B | `sqrt` |
| Cortex-M4F (`fpv4-sp-d16`, `-Os`) | `double`, `NO_LIBM` | 22,212 B | 2,648 B | 2,488 B | 1,128 B | none |
| Cortex-M4F (`fpv4-sp-d16`, `-Os`) | `float` | 13,604 B | 1,328 B | 1,232 B | 528 B | none |
| Cortex-M4F (`fpv4-sp-d16`, `-Os`) | `float`, `NO_LIBM` | 13,940 B | 1,352 B | 1,232 B | 552 B | none |
| Cortex-M0+ (no FPU, `-Os`) | `double`, `NO_LIBM` | 22,468 B | 2,632 B | 2,488 B | 1,096 B | none |
| Cortex-M0+ (no FPU, `-Os`) | `float`, `NO_LIBM` | 16,632 B | 1,456 B | 1,344 B | 640 B | none |

With CMake `Release` (`-O3`), loop unrolling increases Cortex-M7 `double` code
size to 29,580 B Flash (2,568 B `estimate_update` / 2,488 B `estimate_get_ext`
static call-path stack; 3,112 B measured QEMU `mps2-an500` runtime stack
high-water mark).

If refit latency or stack depth exceeds what an interrupt or fast sensor loop
can budget, defer `TRICAL_estimate_update` to a lower-priority task; the
algorithm does not require fixed-rate or every-sample updates.

### Host benchmarks

Measured on an Intel Xeon @ 2.30 GHz (x86-64, GCC 13.3, `-O3 -DNDEBUG`) over
200,000 simulated readings per scenario (bulk-loop averages without per-call
clock overhead). The figures are those of release 2.0.0. Since then a refit has
come to take about 40% less time, and `TRICAL_estimate_get_ext` about 90% less,
measured on an Apple M4 Pro:

| Operation | `double` | `float` | `double`, `NO_LIBM` | `float`, `NO_LIBM` |
|---|---:|---:|---:|---:|
| `TRICAL_measurement_calibrate` | 5.6 ns | 5.5 ns | 5.3 ns | 5.4 ns |
| `TRICAL_estimate_update` (at rest) | 12 ns | 12 ns | 11 ns | 12 ns |
| `TRICAL_estimate_update` (0.1°/sample) | 100 ns (134 ns w/ ref) | 98 ns (121 ns w/ ref) | 149 ns (200 ns w/ ref) | 135 ns (184 ns w/ ref) |
| `TRICAL_estimate_update` (1°/sample) | 377 ns (462 ns w/ ref) | 334 ns (395 ns w/ ref) | 527 ns (764 ns w/ ref) | 460 ns (595 ns w/ ref) |
| `TRICAL_estimate_update` (10°/sample) | 513 ns (600 ns w/ ref) | 462 ns (538 ns w/ ref) | 751 ns (954 ns w/ ref) | 623 ns (832 ns w/ ref) |
| Single refit (`_trical_refit`) | 3.6 µs (4.0 µs w/ ref) | 3.0 µs (3.5 µs w/ ref) | 4.7 µs (6.2 µs w/ ref) | 4.0 µs (4.8 µs w/ ref) |
| `TRICAL_estimate_get_ext` (with variances) | 14.5 µs | 11.9 µs | 26.8 µs | 21.3 µs |

Each refit typically performs a single 10×10 Cholesky factorisation; difficult
geometries may iterate up to a fixed budget of `TRICAL_FIT_BUDGET` (24)
factorisations.

To run the bundled timing harness (`test/benchmark.c`) on your machine:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTRICAL_DISABLE_ASSERTS=ON
cmake --build build --target benchmark
./build/test/benchmark
```

## Testing and verification

The host test suite uses GoogleTest (an installed copy is used if found;
otherwise CMake 3.14+ fetches `v1.14.0`), alongside a standalone C99 bare-metal
test harness (`test/test_target_baremetal.c`).

```sh
cmake -S . -B build
cmake --build build --target unittest test_target_baremetal
ctest --test-dir build --output-on-failure
```

CI enforces the `sfwa/qa` v0.3.0 embedded verification pipeline defined in
`.sfwa-qa.toml` (with live OIDC status badges via `publish-badges.yml`):

* 100% region, function, line, branch, and MC/DC structural coverage across
  `default`, `wide-double`, `no-libm`, and `no-libm-double` builds on x86-64 and
  arm64;
* bidirectional requirements traceability (`spec/reqs/*.toml`);
* MISRA C:2012 static analysis in `strict` mode (0 undeviated findings; audited
  deviations in `docs/misra_deviations.toml`);
* Cortex-M7 bare-metal symbol, Flash/RAM/stack resource, DO-332 deactivated
  code, and QEMU target execution checks (`CCR.DIV_0_TRP=1`,
  `CCR.UNALIGN_TRP=1`).

See `docs/safety_manual.md` for pre-qualification boundaries, compiler
constraints, and integrator verification responsibilities.

## Releases

[![Latest release](https://img.shields.io/github/v/release/sfwa/TRICAL)](https://github.com/sfwa/TRICAL/releases/latest)

TRICAL uses [Semantic Versioning](https://semver.org), sharing the same
release process as [UKF](https://github.com/sfwa/ukf) and
[NMPC](https://github.com/sfwa/nmpc). Version numbers start at 2 (the earlier
UKF-based implementation counts as version 1). Use the
[latest release](https://github.com/sfwa/TRICAL/releases/latest) (`2.0.0`)
and [pin it by its tag](RELEASING.md#using-a-release); `master` carries
`2.0.1-dev` and is not a version to pin.

- [RELEASING.md](RELEASING.md): the compatibility contract (C99 source
  compatibility, compiled static/shared library and `TRICAL_WIDE_TYPE`
  rules, Python bindings, and `sfwa/qa` gates), numerical-change policy, and
  how releases are made.
- [CHANGELOG.md](CHANGELOG.md): what has changed in each release.
- [CONTRIBUTING.md](CONTRIBUTING.md): what a pull request needs.

## Python module

Requires CMake 3.10+ and Python 3. Install the C shared library and Python
bindings with:

```sh
pip install .
```

Alternatively, build `libTRICAL.so` via CMake and set `TRICAL_LIBRARY` to its
path to import the package directly from `python/`.

Run the batch calibration CLI with:

```sh
python -m TRICAL 1.0 1e-6 < /path/to/input.csv > /path/to/output.csv
```

Arguments are `field_norm` and `measurement_noise`. Each newline-terminated
input row contains 3 comma-separated raw readings, or 6 values where the last 3
provide the expected reference field. Calibrated 3-vectors are written to
`stdout`, and the final calibration estimate is written to `stderr`.

Run the Python unit tests with:

```sh
TRICAL_LIBRARY=build/libTRICAL.so python -m unittest discover python/test
```

## Compiling with Texas Instruments Code Composer Studio 5

Import the repository root (`TRICAL`) into a CCS workspace to discover the
included project files and build.

## Changes from version 1

The public function signatures and `state` array layout are unchanged from
version 1. Key differences:

* `TRICAL_estimate_update` accepts `NULL` (or `measurement`) for
  `reference_field`. Providing a reference aligns the scale matrix rotation to
  the reference frame; omitting it constrains the scale matrix to be symmetric.
* The UKF was replaced by cell-gated moment accumulation and hyper-accurate
  quadric fitting with outlier and glitch rejection.
* `measurement_noise` is used only as an initial bound until noise is estimated
  from the data, and `field_norm` no longer needs to be close to `1.0f`.
* `TRICAL_instance_t` no longer stores `state_covariance`; its size is 840 B
  (`double`) or 568 B (`float`) instead of 636 B.
* Average per-sample update cost is lower, while periodic refits take longer
  and require up to ~2.6 KiB stack in `double` mode (~1.3 KiB in `float` mode).
  Cortex-M4F `-Os` code size is ~20.2 KiB (`double`) or ~12.6 KiB (`float`)
  un-GC'd, compared to ~1.2 KiB in v1.
* Added `TRICAL_reset`, `TRICAL_noise_estimate_get`, direct caller writes to
  `instance.state`, and the `TRICAL_NO_LIBM` build option.
