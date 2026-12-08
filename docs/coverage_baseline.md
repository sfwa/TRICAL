# sfwa/TRICAL — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `89a163b`
- **Test suite:** `unit`
- **Compiler & tools:** `Ubuntu clang version 20.1.2 (0ubuntu1~24.04.3)` / `Ubuntu LLVM version 20.1.2`
- **Instrumentation flags:** `-O0 -g -fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc`
- **Counting rules:** `per-instantiation-v2` (version `2`)
- **Template coverage policy:** `per-instantiation` (every template instantiation must independently satisfy statement (region/line), decision/branch, and MC/DC coverage; compile-time-only `constexpr` functions count as uncovered unless called at runtime)
- **Primary config:** `default` — Unit test suite with double-precision wide sums (TRICAL_WIDE_TYPE=double, NDEBUG)
- **Machine-readable snapshot:** [`docs/coverage_baseline.json`](coverage_baseline.json)

### Reproduction

```sh
sfwa-qa coverage --no-html
sfwa-qa coverage --write-baseline
```

## Summary Table

| File | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `include/TRICAL.h` | 11 / 11 (100.00%) | — | — | — | — |
| `src/TRICAL.c` | 261 / 261 (100.00%) | 20 / 20 (100.00%) | 346 / 346 (100.00%) | 162 / 162 (100.00%) | 50 / 50 (100.00%) |
| `src/fit.c` | 739 / 739 (100.00%) | 35 / 35 (100.00%) | 1441 / 1441 (100.00%) | 524 / 524 (100.00%) | 71 / 71 (100.00%) |
| `src/fit.h` | 65 / 65 (100.00%) | — | — | — | — |
| `src/linalg.h` | 58 / 58 (100.00%) | 8 / 8 (100.00%) | 143 / 143 (100.00%) | 34 / 34 (100.00%) | — |
| **TOTAL** | **1134 / 1134 (100.00%)** | **63 / 63 (100.00%)** | **1930 / 1930 (100.00%)** | **720 / 720 (100.00%)** | **121 / 121 (100.00%)** |

## MC/DC Decision Breakdown (Per Instantiation)

Across `sfwa/TRICAL` there are **52** instrumented multi-condition decision instantiation(s) comprising **121** conditions (**52** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/TRICAL.c` | 20 | 20 | 0 | 0 | 50 / 50 (100.00%) |
| `src/fit.c` | 32 | 32 | 0 | 0 | 71 / 71 (100.00%) |
| **TOTAL** | **52** | **52** | **0** | **0** | **121 / 121 (100.00%)** |

## Uncovered MC/DC Decisions

**0** decision instantiation(s) have uncovered MC/DC independence pairs (**0** missed conditions).
