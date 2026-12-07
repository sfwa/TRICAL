# sfwa/TRICAL — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `6299b0c`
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
| `src/TRICAL.c` | 242 / 242 (100.00%) | 20 / 20 (100.00%) | 306 / 306 (100.00%) | 148 / 148 (100.00%) | 48 / 48 (100.00%) |
| `src/fit.c` | 727 / 727 (100.00%) | 34 / 34 (100.00%) | 1116 / 1116 (100.00%) | 492 / 492 (100.00%) | 68 / 68 (100.00%) |
| `src/fit.h` | 75 / 75 (100.00%) | — | — | — | — |
| `src/linalg.h` | 53 / 53 (100.00%) | 6 / 6 (100.00%) | 107 / 107 (100.00%) | 32 / 32 (100.00%) | — |
| **TOTAL** | **1108 / 1108 (100.00%)** | **60 / 60 (100.00%)** | **1529 / 1529 (100.00%)** | **672 / 672 (100.00%)** | **116 / 116 (100.00%)** |

## MC/DC Decision Breakdown (Per Instantiation)

Across `sfwa/TRICAL` there are **50** instrumented multi-condition decision instantiation(s) comprising **116** conditions (**50** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/TRICAL.c` | 19 | 19 | 0 | 0 | 48 / 48 (100.00%) |
| `src/fit.c` | 31 | 31 | 0 | 0 | 68 / 68 (100.00%) |
| **TOTAL** | **50** | **50** | **0** | **0** | **116 / 116 (100.00%)** |

## Uncovered MC/DC Decisions

**0** decision instantiation(s) have uncovered MC/DC independence pairs (**0** missed conditions).
