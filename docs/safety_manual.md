# sfwa/TRICAL — AC 20-148 Reusable Software Component (RSC) Safety Manual

> **Pre-Qualification Notice (FAA AC 20-148 / RTCA DO-178C §12.1 / DO-330):**
> This document defines the usage domain, environmental assumptions, resource bounds,
> defensive preconditions, and integrator responsibilities for **sfwa/TRICAL** (real-time
> tri-axial field sensor scale, bias, and alignment calibration library). It supports
> upstream pre-qualification evidence generation via `sfwa/qa` v0.3.0. Final
> certification credit for any target aircraft or system remains the responsibility of
> the certification applicant / system integrator.

## Scope & Pre-Qualification Boundary

### Component Identity & Functional Scope

`sfwa/TRICAL` is a self-contained ISO C99 library implementing real-time, bounded-time,
zero-allocation ellipsoid calibration and optional reference-field alignment for tri-axial
field sensors (such as strapdown magnetometers).

Owned pre-qualified source artifacts:
- Public API header: `include/TRICAL.h`
- Internal fitting declarations and tuning parameters: `src/fit.h`
- Fixed-size dense linear algebra kernels: `src/linalg.h`
- Public API, cell gating, outlier/glitch rejection, and state lifecycle: `src/TRICAL.c`
- Moment accumulation, hyper-accurate Taubin ellipsoid fitting, polar rotation alignment,
  covariance/variance propagation, and calibration geometry: `src/fit.c`

Explicitly outside the pre-qualified flight boundary:
- Host unit tests (`test/*.cpp`, `test/support.h`), benchmark (`test/benchmark.c`), and
  bare-metal verification harness (`test/test_target_baremetal.c`)
- Python ctypes wrapper and table-generation tools (`python/`, `setup.py`, `tools/`)

### Pre-Qualification Boundary

Upstream `sfwa/qa` CI generates a reproducible Pre-Qualification Data Package (QDP)
containing requirements specifications (`spec/reqs/*.toml`), bidirectional traceability
matrix (`rtm.json` / `rtm.md`), Software Verification Results (`svr.json` / `svr.md`),
QEMU Cortex-M7 target execution results (`target_svr.json` / `target_svr.md`), 100%
Clang structural coverage including MC/DC (`coverage_result.json`), LLVM IR data and
control coupling analysis (`coupling.json`), MISRA C:2012 static analysis (`misra.json`),
Cortex-M7 static stack/call-graph and Flash/RAM resource analysis (`resources.json`),
DO-332 / deactivated-code audit (`do332.json`), Software Configuration Index (`SCI.json`),
Version Description Document (`VDD.md`), Open Problem Report snapshot (`OPR.json`), and
DO-178C Annex A DAL A compliance scorecard (`scorecard.json`).

Host compilers, `cppcheck`, `llvm-cov`, QEMU, and `sfwa-qa` are **not** DO-330 qualified
tools. The certification applicant owns system-level requirements allocation, flight
target hardware verification, DO-330 tool qualification or independent review of tool
outputs, source-to-object-code verification (DAL A), and formal SQA/SOI records.

## Target Environment & Compiler Constraints

- **Language Standard:** Strict ISO C99 (`-std=c99`, GNU extensions disabled).
- **Floating-Point ABI & Hardware FPU:** IEEE-754 binary32 (`float`) and binary64
  (`double`) arithmetic are required. Bit-pattern finiteness checks assume IEEE-754
  single-precision (8-bit exponent `0x7f800000`) and double-precision (11-bit exponent
  `0x7ff`) representations with consistent byte order between floating-point and integer
  types.
- **Verified Bare-Metal Target Profile:** Arm Cortex-M7 (`-mcpu=cortex-m7 -mthumb
  -mfpu=fpv5-d16 -mfloat-abi=hard -O2 -DNDEBUG -fno-math-errno`). Under this profile,
  hardware `vsqrt.f32` / `vsqrt.f64` instructions are emitted with zero `libm` calls,
  zero double soft-float helpers, zero heap allocation, and zero C++ runtime/exception
  symbols.
- **Wide Accumulator Precision (`TRICAL_WIDE_TYPE`):** Defaults to `float` (recommended
  for embedded FPU and soft-float targets), with automatic running sum halving at
  `TRICAL_COUNT_MAX` (`131072`) samples. Double-precision mode (`-DTRICAL_WIDE_TYPE=double`)
  is available for ultra-low-noise sensors (< 0.1% of field norm) or fine noise estimation.
  All translation units sharing a `TRICAL_instance_t` **must** be compiled with the same
  `TRICAL_WIDE_TYPE` definition.
- **Compiler Flags Prohibited:** Do **not** enable `-ffast-math`, `-ffinite-math-only`,
  or `-funsafe-math-optimizations`, which violate NaN/Inf comparison semantics relied upon
  by defensive checks (`!(d > 0)`, `!(norm > 0)`). `-fno-math-errno` is permitted and
  recommended so `sqrt`/`sqrtf` lower directly to hardware instructions.
- **External C Library Dependencies:** Only `memcpy`, `memset`, and `memcmp` from
  `<string.h>`, plus `sqrt`/`sqrtf` from `<math.h>` by default (which lower to hardware
  `vsqrt.f64`/`vsqrt.f32` under `-fno-math-errno` on FPU targets). Building with
  `-DTRICAL_NO_LIBM=ON` (`-DTRICAL_NO_LIBM=1`) removes `<math.h>` and `-lm` completely,
  using hardware FP square-root builtins (`__builtin_sqrtf`/`__builtin_sqrt`) when
  `-fno-math-errno` is active on supported FPU targets or portable IEEE-754 software
  helpers (`_trical_sqrtf`, `_trical_rsqrtf`, `_trical_sqrtd`) in `src/fit.c` otherwise.

## Execution, Concurrency & Timing Assumptions

- **Single-Threaded Instance Ownership:** `TRICAL_instance_t` contains no internal locks
  and no mutable global or static variables (`0` mutable globals verified by
  `sfwa-qa coupling`). Multiple independent `TRICAL_instance_t` instances may be used
  concurrently on separate threads/cores. Concurrent access to the **same** instance must
  be externally synchronized by the integrator.
- **Deterministic Bounded Execution:**
  - `TRICAL_measurement_calibrate`: O(1) fixed arithmetic (9 multiplies, 9 adds, 3
    subtracts), strictly single-precision.
  - `TRICAL_estimate_update`: O(1) bounded work per call. Most calls (sensor at rest
    after cell quota) exit in a handful of operations; cell updates perform 35 monomial
    multiply-adds; periodic refits are bounded by `TRICAL_FIT_BUDGET` (`24`) Cholesky
    factorizations of a 10×10 matrix, `TRICAL_ITERATIONS_MAX` (`12`) inverse iterations,
    and `12` cyclic Jacobi sweeps per 3×3 eigendecomposition.
  - `TRICAL_estimate_get_ext`: Performs one 10×10 Cholesky factorization (retried with a
    larger shift if need be, within `TRICAL_FIT_BUDGET`), one 3×3 eigendecomposition, and 12
    forward substitutions for analytic variance propagation; call from a
    background/telemetry rate task rather than a tight ISR loop.
  - `TRICAL_information_get`: O(1) bounded work (at most 9 products with the 10×10 moment
    matrix and 45 ten-term dot products, plus their operands), which takes about as long
    as `TRICAL_estimate_get_ext`; call it from the same kind of task.
- **Zero Recursion & Zero Dynamic Dispatch:** Verified acyclic static call graph (`0`
  recursion cycles, `0` indirect function calls) by `sfwa-qa resources` and
  `sfwa-qa coupling`.
- **No Interrupt / OS Assumptions:** All entry points are pure synchronous functions with
  no OS, timer, I/O, or interrupt dependencies.

## Memory & Resource Guarantees

- **Zero Dynamic Memory Allocation:** No calls to `malloc`, `calloc`, `realloc`, or
  `free` (`zero-heap` profile enforced on bare-metal archive).
- **Zero Mutable Static RAM:** `.data = 0` bytes, `.bss = 0` bytes, `.noinit = 0` bytes;
  all estimator state resides in caller-allocated `TRICAL_instance_t`.
- **Static Instance Footprint:** Compile-time static assertion enforces
  `sizeof(TRICAL_instance_t) <= 2048` bytes (exact size is `840` bytes with
  `TRICAL_WIDE_TYPE=double`, `568` bytes with `TRICAL_WIDE_TYPE=float`).
- **Stack Usage Guarantees (`cortex-m7`, `-O2 -DNDEBUG -fno-math-errno`):**
  - Zero dynamic stack allocation (`forbid_dynamic_stack = true`, no VLAs or `alloca`).
  - Zero recursion (`forbid_recursion = true`).
  - External libc calls (`memcpy`, `memset`, `memcmp`) are bounded leaf routines verified
    via `arm-none-eabi-objdump` disassembly of `thumb/v7e-m+dp/hard/libc.a` (`0 B`,
    `12 B`, `8 B` respectively; conservative `16 B` upper bound applied to each).
  - Measured CI baseline (`libTRICALstatic.a`, `TRICAL_WIDE_TYPE=double`, Arm GNU 14.3.1,
    CMake Release `-O3` + target flags):
    - Flash: `29,580 B` (budget `36,864 B`; `-Os` is `14,332 B`, `-O2` is `16,508 B`)
    - Static RAM: `0 B` (`.data = 0 B`, `.bss = 0 B`, `.noinit = 0 B`; budget `0 B`)
    - Maximum single-function stack frame: `2,160 B` (`_trical_variance`; budget `3,584 B`)
    - Worst-case static call-path stack depth: `2,568 B` (exact upper bound, `0`
      unresolved external/indirect calls; budget `4,608 B`)
    - QEMU Cortex-M7 (`mps2-an500`, `DIV_0_TRP=1`, `UNALIGN_TRP=1`) runtime stack
      high-water mark: `3,112 B` (budget `8,192 B`)
  - Exact per-commit figures are continuously re-verified and recorded in
    `resources.json` and `target_svr.json`.

## Input Validation & Defensive Preconditions

### Caller Preconditions (Required by Integrator)

- **Non-NULL Pointers:** All pointer arguments (`instance`, `measurement`,
  `bias_estimate`, `scale_estimate`, `bias_estimate_variance`,
  `scale_estimate_variance`, `calibrated_measurement`, `information`) must be non-NULL,
  except `reference_field` in `TRICAL_estimate_update`, which may be `NULL` (or equal to
  `measurement`), and `linearization` and `admitted` in `TRICAL_information_get`, which
  may be `NULL`.
- **Initialization Before Use:** `TRICAL_init(instance)` must be called before any other
  API function on `instance`.
- **No Invalid Output Aliasing:** In `TRICAL_estimate_get`, `TRICAL_estimate_get_ext` and
  `TRICAL_information_get`, all output buffer pointers must be distinct (non-aliasing). In
  `TRICAL_measurement_calibrate`, `measurement` and `calibrated_measurement` **may**
  alias identically.
- **Raw Sensor Input Rule:** Pass only **raw** sensor measurements to
  `TRICAL_estimate_update`; never feed back calibrated outputs from
  `TRICAL_measurement_calibrate`.
- **Debug Assertions vs Release Defensive Checks:** Debug builds enable standard `assert()`
  checks on pointer preconditions and setter argument bounds. Release/flight builds
  (`-DNDEBUG`) compile assertions out while preserving all runtime finiteness and range
  guards.

### Runtime Defensive Guarantees

- `TRICAL_norm_set`: Ignores non-finite norms, norms outside `[TRICAL_NORM_MIN,
  TRICAL_NORM_MAX]` (`[1e-12, 1e12]`), and norms for which the rescaled estimate would
  overflow `float`, leaving `instance->field_norm` and `instance->state` unchanged.
- `TRICAL_noise_set`: Ignores non-positive or non-finite noise values.
- `TRICAL_estimate_update`: Safely ignores non-finite measurements, unusable public
  `field_norm` values, invalid caller writes to `instance->state` (restoring the last
  published state), non-finite or zero-length `reference_field` vectors, isolated
  glitches, and out-of-range spikes; automatically restarts estimation on sustained
  multi-location sensor shifts (`TRICAL_REJECT_LIMIT`).
- `TRICAL_information_get`: Returns `0`, and a weight of `0` through `admitted`, if
  `instance` or `information` is `NULL`, no measurement has been admitted, the public
  `field_norm` is unusable, or an entry of the matrix is not a finite `float` (for example,
  because `linearization` is not finite). The caller must then ignore `information`. It
  never modifies the instance.
- Internal Solvers: Cholesky factorization rejects non-positive or `NaN` pivots; quadric
  conversion rejects non-ellipsoids, extreme axis ratios (`> TRICAL_AXIS_RATIO_MAX`), and
  implausible ellipsoid sizes; `_publish` verifies every published bias and scale entry is
  a finite `float` before committing to `instance->state`.

## Known Limitations, Deviations & Open Problem Reports

- **Algorithmic / Physical Assumptions:**
  - TRICAL assumes the true local magnetic/field vector has constant magnitude
    `field_norm` in the sensor frame (rigid rotation + affine soft-iron/hard-iron model).
    Time-varying external interference degrades fit quality and increases
    `TRICAL_noise_estimate_get`.
  - Without `reference_field`, the scale matrix is constrained to be symmetric positive
    definite (no external frame alignment rotation is observable from magnitude alone).
  - In `TRICAL_WIDE_TYPE=float` mode, reduced significand precision limits calibration
    accuracy for low-noise sensors or large biases relative to `double` mode.
  - `TRICAL_measurement_count_get` and internal `reference_count` saturate at `UINT_MAX`;
    internal `pending` and `reject_count` saturate at `0xffffu`.
- **MISRA C:2012 Policy & Deviations:**
  - Checked via `cppcheck --addon=misra` in `strict` mode (0 undeviated violations across
    Mandatory, Required, and Advisory rules; stale deviations fail CI).
  - Four audited deviations are tracked in `docs/misra_deviations.toml`: `DEV-TRICAL-001`
    (external linkage of public C99 API entry points under Rule 8.7), `DEV-TRICAL-002`
    (intentional `memcmp` bit-pattern equality checks on contiguous floating-point state
    and quadric arrays under Rule 21.16), `DEV-TRICAL-003` (external linkage of five
    internal `src/fit.h` helpers for white-box unit tests, and of the public
    `TRICAL_information_get` in the same file, under Rule 8.7), and
    `DEV-TRICAL-004` (`TRICAL_WIDE_CAT_` token pasting in `src/linalg.h` for compile-time
    `TRICAL_WIDE_TYPE` detection under Rule 20.10).
  - Open-source `cppcheck` covers a subset of MISRA C:2012 rules (~131 rules, 0
    directives); integrators requiring full DO-178C Table A-5.4 credit must run a
    qualified MISRA C:2012 analyzer.
- **Deactivated Code:** All compile-time configuration switches (`TRICAL_WIDE_TYPE`,
  `TRICAL_WIDE_IS_FLOAT`, `TRICAL_NO_LIBM`, `TRICAL_HAVE_HW_SQRT*`, `TRICAL_COUNT_MAX`,
  `TRICAL_*` tuning macros, platform feature guards, and CMake options) are documented in
  `docs/deactivated_code.toml` and verified by `sfwa-qa do332`.
- **Open Problem Reports:** Snapshotted at QDP generation time in `OPR.json` / `OPR.md`
  for formal CCB disposition by the integrator.

## Integrator Verification Responsibilities

To claim DO-178C / ED-12C certification credit incorporating `sfwa/TRICAL`, the system
integrator / applicant must:

1. **System Requirements Allocation & Review:** Allocate aircraft/system requirements to
   `spec/reqs/*.toml` HLR/LLR items and perform independent review of requirements,
   design, code, and test procedures as required by the target DAL.
2. **Flight Target Hardware Execution (DO-178C §6.4.3):** Compile `sfwa/TRICAL` with the
   exact flight compiler, flags, and `TRICAL_WIDE_TYPE` configuration, and execute the
   requirements-based test suite on flight target hardware.
3. **Timing & Resource Closure:** Measure worst-case execution time (WCET) on target
   hardware (including cache/branch-predictor effects) and verify linked flight-image
   Flash, RAM, and stack margins (including interrupt stack frames) against system
   budgets.
4. **Structural Coverage & Object Code Verification:** For DAL A, verify source-to-object
   code traceability (DO-178C §6.4.4.2.b) and qualify coverage/verification tools per
   DO-330 (or perform independent manual review of outputs).
5. **Custom Tuning Constant Re-Verification:** If any `TRICAL_*` macro in `src/fit.h` is
   overridden from its default value, update `docs/deactivated_code.toml` if needed and
   re-run the full verification and structural coverage suite.
6. **Configuration Management & Problem Reporting:** Archive the release QDP (`SCI.json`,
   `VDD.md`, `OPR.json`, `SHA256SUMS.txt`) in the applicant's SCM system and disposition
   any open problem reports through the Configuration Control Board (CCB).
