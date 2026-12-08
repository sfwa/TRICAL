# Contributing to TRICAL

Thank you for helping. A contribution needs three things, and the maintainers
do the rest:

1. **A clear explanation** in the pull request: what changes, why, and how it
   was checked.
2. **Regression and coverage verification** that fits the change. Library
   sources under `include/` and `src/` are maintained at **100%
   region/line/branch/MC/DC coverage** across `double`, `float`, and
   `TRICAL_NO_LIBM` builds, strict **MISRA-C:2012**, and bidirectional
   requirements traceability (`@implements` / `@verifies`) via `sfwa/qa`.
3. **Documentation** for anything a user can see: the README,
   [`docs/safety_manual.md`](docs/safety_manual.md), or header comments, as
   fits.

The pull request template asks for a one-line changelog entry and what you
think the change does to compatibility. A best guess is fine. The maintainers
classify changes, maintain [CHANGELOG.md](CHANGELOG.md), and cut releases
([RELEASING.md](RELEASING.md)). You do not need to edit the changelog or
choose a version in a normal pull request.

## Build and test

```sh
# C99 library + C++ GoogleTest suite (double and float wide-sum modes)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTRICAL_WARNINGS_AS_ERRORS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure

# Python bindings
TRICAL_LIBRARY=build/libTRICAL.so python3 -m unittest discover python/test
```

Library code under `include/` and `src/` must remain C99, zero-allocation,
zero static mutable RAM, and warning-free under `-Wall -Wextra -Wpedantic
-Wshadow -Wconversion -Wdouble-promotion -Wstrict-prototypes
-Wmissing-prototypes -Wcast-qual -Werror`.

## Numerical changes

If your change can alter calibration accuracy, convergence, noise estimation,
or glitch rejection, describe the affected configurations (`TRICAL_WIDE_TYPE`,
`TRICAL_NO_LIBM`) and test/benchmark evidence in the pull request. The
maintainers include this in the release notes.

## Interfaces

The interfaces covered by the
[compatibility contract](RELEASING.md#the-compatibility-contract) cannot change
incompatibly outside a major release. Internal fields under
`TRICAL_instance_t.priv` and internal helpers in `src/fit.h` / `src/linalg.h`
are not covered.
