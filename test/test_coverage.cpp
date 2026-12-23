/*
Targeted boundary, defensive-guard, and MC/DC branch-verification unit tests
for TRICAL (both TRICAL_WIDE_TYPE=double and TRICAL_WIDE_TYPE=float).
*/

#include <gtest/gtest.h>

#include <cfloat>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>

/* C++ has no 'restrict' qualifier. Just ignore it. */
#define restrict

#include "TRICAL.h"
#include "fit.h"
#include "linalg.h"
#include "support.h"

namespace {

const bool kWideIsFloat = (sizeof(trical_wide_t) == sizeof(float));
const float kNaNF = std::numeric_limits<float>::quiet_NaN();
const float kInfF = std::numeric_limits<float>::infinity();
const trical_wide_t kNaNW = std::numeric_limits<trical_wide_t>::quiet_NaN();
const trical_wide_t kInfW = std::numeric_limits<trical_wide_t>::infinity();
const trical_wide_t kMaxW = std::numeric_limits<trical_wide_t>::max();

void accumulate_unit_sphere(TRICAL_instance_t &cal, int n, float radius = 1.0f,
                            float ox = 0.0f, float oy = 0.0f, float oz = 0.0f) {
    for (int i = 0; i < n; i++) {
        const float z = 1.0f - 2.0f * (static_cast<float>(i) + 0.5f) /
                               static_cast<float>(n);
        const float r = std::sqrt(1.0f - z * z);
        const float phi = 2.3999632f * static_cast<float>(i);
        const float x[3] = {
            ox + radius * r * std::cos(phi),
            oy + radius * r * std::sin(phi),
            oz + radius * z
        };
        _trical_moments_accumulate(cal.priv.moments, x);
    }
}

bool state_is_finite(const TRICAL_instance_t &cal) {
    for (int i = 0; i < TRICAL_STATE_DIM; i++) {
        if (!std::isfinite(cal.state[i])) {
            return false;
        }
    }
    return true;
}

} /* namespace */

/*
Verify that trical_eigen_sym3 terminates cleanly after its bounded 12 Jacobi
sweeps when non-finite entries prevent the off-diagonal convergence test.
*/
/* @verifies REQ-LA-001, REQ-LA-005 [robustness] */
TEST(LinAlg, EigenSym3BoundedSweepsOnNonFinite) {
    const trical_wide_t a[9] = {
        1, kNaNW, 0,
        kNaNW, 1, 0,
        0, 0, 1
    };
    trical_wide_t w[3], v[9];

    trical_eigen_sym3(a, w, v);
    EXPECT_TRUE(std::isnan(static_cast<double>(w[0])) ||
                std::isfinite(static_cast<double>(w[2])));
}

/*
Verify that the 16-bit pending and reject_count counters saturate at 0xffffu
rather than wrapping around.
*/
/* @verifies REQ-EST-006, REQ-EST-007 [robustness] */
TEST(TRICAL, SaturationOfPendingAndRejectCounters) {
    TRICAL_instance_t cal;
    const float valid[3] = { 1.0f, 0.0f, 0.0f };
    const float far_pt[3] = { 100.0f, 0.0f, 0.0f };

    TRICAL_init(&cal);
    TRICAL_estimate_update(&cal, valid, nullptr);
    ASSERT_EQ(1u, cal.priv.started);

    /* Saturate pending counter at 0xffffu */
    cal.priv.pending = 0xffffu;
    TRICAL_estimate_update(&cal, valid, nullptr);
    EXPECT_EQ(0xffffu, cal.priv.pending);

    /* Saturate reject_count at 0xffffu on repeated same-place out-of-range */
    cal.priv.reject_count = 0xffffu;
    cal.priv.reject_kind = 1u;
    cal.priv.reject_moved = 0u;
    std::memcpy(cal.priv.reject_anchor, far_pt, sizeof(far_pt));
    TRICAL_estimate_update(&cal, far_pt, nullptr);
    EXPECT_EQ(0xffffu, cal.priv.reject_count);
}

/*
Verify TRICAL_norm_set leaves externally written state untouched until the next
update, and rolls back field_norm when republication overflows single precision.
*/
/* @verifies REQ-API-004, REQ-API-005, REQ-FIT-017 [robustness] */
TEST(TRICAL, NormSetSkipsModifiedStateAndRollsBackFailedRepublish) {
    TRICAL_instance_t cal;
    const float valid[3] = { 1.0f, 0.0f, 0.0f };

    TRICAL_init(&cal);
    TRICAL_estimate_update(&cal, valid, nullptr);
    ASSERT_EQ(1u, cal.priv.started);

    /* (started=T, !_state_written=F): caller wrote state, norm_set skips republish */
    cal.state[0] = 0.25f;
    TRICAL_norm_set(&cal, 2.0f);
    EXPECT_FLOAT_EQ(2.0f, TRICAL_norm_get(&cal));
    EXPECT_FLOAT_EQ(0.25f, cal.state[0]);

    /* (started=T, !_state_written=T, _trical_republish!=0): rollback field_norm */
    std::memcpy(cal.priv.published, cal.state, sizeof(cal.state));
    cal.priv.scale = 1e-30f;
    TRICAL_norm_set(&cal, TRICAL_NORM_MAX);
    EXPECT_FLOAT_EQ(2.0f, TRICAL_norm_get(&cal));
}

/*
Verify TRICAL_estimate_update defensive guards: failed lazy start, failed
sustained-shift restart, and calibrated-norm overflow during fit-gate checks.
*/
/* @verifies REQ-EST-004, REQ-EST-007 [robustness] */
TEST(TRICAL, EstimateUpdateHandlesStartFailureAndNormOverflow) {
    const float valid[3] = { 1.0f, 0.0f, 0.0f };

    /* 1. Lazy start fails when unstarted state equals published and is singular */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        cal.state[3] = cal.state[7] = cal.state[11] = -1.0f;
        std::memcpy(cal.priv.published, cal.state, sizeof(cal.state));
        TRICAL_estimate_update(&cal, valid, nullptr);
        EXPECT_EQ(0u, cal.priv.started);
        EXPECT_EQ(1u, TRICAL_measurement_count_get(&cal));
    }

    /* 2. Out-of-range restart fails when scale matrix is singular -> clears reject_count */
    {
        TRICAL_instance_t cal;
        const float anchor[3] = { 20.0f, 0.0f, 0.0f };
        const float moved[3] = { 21.0f, 0.0f, 0.0f };

        TRICAL_init(&cal);
        TRICAL_estimate_update(&cal, valid, nullptr);
        ASSERT_EQ(1u, cal.priv.started);
        cal.state[3] = cal.state[7] = cal.state[11] = -1.0f;
        std::memcpy(cal.priv.published, cal.state, sizeof(cal.state));
        cal.priv.reject_count = TRICAL_REJECT_LIMIT;
        cal.priv.reject_kind = 1u;
        cal.priv.reject_moved = 1u;
        std::memcpy(cal.priv.reject_anchor, anchor, sizeof(anchor));
        TRICAL_estimate_update(&cal, moved, nullptr);
        EXPECT_EQ(0u, cal.priv.reject_count);
    }

    /* 3. Fit-gate check rejects non-finite calibrated norm (!isfinite_f(norm)) */
    {
        TRICAL_instance_t cal;
        const float m[3] = { 1.5f, 0.0f, 0.0f };

        TRICAL_init(&cal);
        TRICAL_estimate_update(&cal, valid, nullptr);
        cal.state[3] = 1e25f;
        std::memcpy(cal.priv.published, cal.state, sizeof(cal.state));
        cal.priv.fit_gate = 0.25f;
        cal.priv.data_range2 = 1e6f;
        cal.priv.scale = 1.0f;
        const double used_before = static_cast<double>(cal.priv.moments[0]);
        TRICAL_estimate_update(&cal, m, nullptr);
        EXPECT_EQ(used_before, static_cast<double>(cal.priv.moments[0]));
    }
}

/*
Verify quadric normalisation, quadric-to-calibration overflow/subnormal guards,
and polar rotation overflow boundaries in both double and float modes.
*/
/* @verifies REQ-FIT-001, REQ-FIT-002, REQ-FIT-007, REQ-FIT-008, REQ-FIT-009, REQ-FIT-010, CON-004 [robustness] */
TEST(Fit, QuadricAndPolarOverflowGuards) {
    /* _quadric_normalise with zero norm via _trical_quadric_translate */
    {
        trical_wide_t zero_q[10] = { 0 };
        const trical_wide_t delta[3] = { 0, 0, 0 };
        _trical_quadric_translate(zero_q, delta);
        EXPECT_EQ(0, zero_q[0]);
    }

    /* _trical_quadric_to_calibration: rho == +Inf (!(rho > 0) false, !isfinite true) */
    {
        const trical_wide_t q_inf_rho[10] = { 1, 1, 1, 0, 0, 0, kMaxW, 0, 0, -1 };
        trical_wide_t c[3], a[9];
        EXPECT_EQ(-1, _trical_quadric_to_calibration(q_inf_rho, c, a));
    }

    /* _trical_quadric_to_calibration: finite rho > 0, non-finite centre[i] (subnormal w0) */
    {
        const trical_wide_t w0 = kWideIsFloat
            ? static_cast<trical_wide_t>(1e-44f)
            : static_cast<trical_wide_t>(1e-322);
        const trical_wide_t qx = kWideIsFloat
            ? static_cast<trical_wide_t>(1e-4f)
            : static_cast<trical_wide_t>(1e-12);
        const trical_wide_t q_inf_c[10] = { w0, w0, w0, 0, 0, 0, qx, 0, 0, 0 };
        trical_wide_t c[3], a[9];
        EXPECT_EQ(-1, _trical_quadric_to_calibration(q_inf_c, c, a));
    }

    /* _trical_quadric_to_calibration: finite rho & centre, non-finite d[i] = sqrt(w/rho) */
    {
        const trical_wide_t w_big = kWideIsFloat
            ? static_cast<trical_wide_t>(1e35f)
            : static_cast<trical_wide_t>(1e300);
        const trical_wide_t q0_tiny = kWideIsFloat
            ? static_cast<trical_wide_t>(-1e-35f)
            : static_cast<trical_wide_t>(-1e-300);
        const trical_wide_t q_inf_d[10] = {
            w_big, w_big, w_big, 0, 0, 0, 0, 0, 0, q0_tiny
        };
        trical_wide_t c[3], a[9];
        EXPECT_EQ(-1, _trical_quadric_to_calibration(q_inf_d, c, a));
    }

    /* _trical_polar_rotation: norm1 == +Inf */
    {
        const trical_wide_t big = kWideIsFloat
            ? static_cast<trical_wide_t>(1e25f)
            : static_cast<trical_wide_t>(1e200);
        const trical_wide_t k_big[9] = { big, 0, 0, 0, big, 0, 0, 0, 0 };
        trical_wide_t q[9];
        EXPECT_EQ(-1, _trical_polar_rotation(k_big, q));
    }

    /* _trical_polar_rotation: finite norm1, norm2 == +Inf at IEEE-754 boundary
       (verified invariant across FMA contraction/operand orders and both libm
       and TRICAL_NO_LIBM square roots) */
    {
        const std::array<trical_wide_t, 9> k_bdy = kWideIsFloat
            ? std::array<trical_wide_t, 9>{{
                  static_cast<trical_wide_t>(1.6922007319007461e19f),
                  static_cast<trical_wide_t>(-7.3435677931717263e18f), 0,
                  static_cast<trical_wide_t>(7.3435688926833541e18f),
                  static_cast<trical_wide_t>(1.6922008418519089e19f), 0,
                  0, 0, 0
              }}
            : std::array<trical_wide_t, 9>{{
                  static_cast<trical_wide_t>(1.2285597831887671e154),
                  static_cast<trical_wide_t>(-5.3696740496373251e153), 0,
                  static_cast<trical_wide_t>(5.3696740496373266e153),
                  static_cast<trical_wide_t>(1.2285597831887672e154), 0,
                  0, 0, 0
              }};
        trical_wide_t q[9];
        EXPECT_EQ(-1, _trical_polar_rotation(k_bdy.data(), q));
    }
}

/*
Verify _trical_start validation guards, _noise_assumed mid-range branch, and
_gate_update cell_quota 60000 ceiling.
*/
/* @verifies REQ-API-006, REQ-FIT-002, REQ-FIT-011, REQ-FIT-012, CON-004 [normal, robustness] */
TEST(Fit, StartAndGateBoundaryValidation) {
    TRICAL_instance_t cal;

    /* _trical_start: field_norm non-finite, below MIN, above MAX */
    TRICAL_init(&cal);
    cal.field_norm = kNaNF;
    EXPECT_EQ(-1, _trical_start(&cal, nullptr));
    cal.field_norm = TRICAL_NORM_MIN * 0.5f;
    EXPECT_EQ(-1, _trical_start(&cal, nullptr));
    cal.field_norm = TRICAL_NORM_MAX * 2.0f;
    EXPECT_EQ(-1, _trical_start(&cal, nullptr));

    /* _trical_start: axis ratio > TRICAL_AXIS_RATIO_MAX (wmax > ratio2 * wmin) */
    TRICAL_init(&cal);
    cal.state[3] = 9.0f; /* I + D = diag(10, 1, 1) -> ratio 10 > 8 */
    EXPECT_EQ(-1, _trical_start(&cal, nullptr));

    /* _trical_start: float overflow of wmax = +Inf */
    if (kWideIsFloat) {
        TRICAL_init(&cal);
        cal.state[3] = cal.state[7] = cal.state[11] = 1e25f;
        EXPECT_EQ(-1, _trical_start(&cal, nullptr));
    }

    /* _trical_start: wmin > TRICAL_SCALE_MAX (1e15) */
    TRICAL_init(&cal);
    cal.field_norm = TRICAL_NORM_MAX;
    cal.state[3] = cal.state[7] = cal.state[11] = 1e-6f - 1.0f;
    EXPECT_EQ(-1, _trical_start(&cal, nullptr));

    /* _noise_assumed mid-range (between 0.03 and 0.05) */
    TRICAL_init(&cal);
    TRICAL_noise_set(&cal, 0.04f);
    ASSERT_EQ(0, _trical_start(&cal, nullptr));
    EXPECT_GT(cal.priv.gate, TRICAL_GATE);

    /* _gate_update quota >= 60000 saturation */
    accumulate_unit_sphere(cal, 20);
    cal.priv.noise_estimate = 20.0f;
    /* Keep moments[0] < TRICAL_NOISE_MIN_COUNT so noise_estimate isn't lowered */
    cal.priv.moments[0] = 10;
    for (int i = 1; i < TRICAL_NUM_MOMENTS; i++) {
        cal.priv.moments[i] *= static_cast<trical_wide_t>(0.5);
    }
    _trical_refit(&cal);
    EXPECT_EQ(60000u, cal.priv.cell_quota);
}

/*
Verify _ellipsoid, _prior_init, and _regularisation defensive and boundary paths.
*/
/* @verifies REQ-FIT-002, REQ-FIT-009, REQ-FIT-014, REQ-FIT-015, REQ-FIT-016, CON-004 [robustness] */
TEST(Fit, PriorAndRegularisationEdgeCases) {
    /* 1. _ellipsoid rho <= 0 and rho == +Inf via _prior_init (both theta0 and quadric) */
    {
        TRICAL_instance_t cal;
        float var[TRICAL_STATE_DIM];

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);

        /* theta0 with rho <= 0 (empty ellipsoid: x^2+y^2+z^2+1=0) */
        TRICAL_instance_t t1 = cal;
        t1.priv.quadric_prior[9] = 1;
        _trical_variance(&t1, var);
        _trical_refit(&t1);
        EXPECT_TRUE(state_is_finite(t1));

        /* theta0 with finite centre and rho == +Inf */
        TRICAL_instance_t t2 = cal;
        t2.priv.quadric_prior[6] = kWideIsFloat
            ? static_cast<trical_wide_t>(1e25f)
            : static_cast<trical_wide_t>(1e200);
        _trical_variance(&t2, var);
        _trical_refit(&t2);
        EXPECT_TRUE(state_is_finite(t2));

        /* valid theta0, invalid priv.quadric -> _prior_init second condition true */
        TRICAL_instance_t t3 = cal;
        t3.priv.quadric[9] = 1;
        _trical_variance(&t3, var);
        _trical_refit(&t3);
        EXPECT_TRUE(state_is_finite(t3));
    }

    /* 2. _prior_init: fit < 0 clamp (tiny negative moment) */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        /* Subtract tiny excess on x^4 so theta0' M theta0 < 0 while gradient2 > 0 */
        cal.priv.moments[20] -= static_cast<trical_wide_t>(1e-2);
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 3. _prior_init: gradient2 > 0 && fit >= 0 -> (T, F) via NaN high-order moment;
          also hits _fit_step probe _factorise != 0! */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.priv.moments[20] = kNaNW;
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 4. _prior_init: evidence2 = +Inf/+Inf = NaN -> beta >= 0 false & excess <= 0 false */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        /* small ellipsoids, so that only the terms in x^4 overflow in the
           misfit, whatever order they are added up in */
        for (int i = 0; i < 10; i++) {
            const trical_wide_t factor =
                static_cast<trical_wide_t>((i < 9) ? 40 : 2);

            cal.priv.quadric_prior[i] *= factor;
            cal.priv.quadric[i] *= factor;
        }
        cal.priv.moments[0] = static_cast<trical_wide_t>(10);
        cal.priv.moments[4] = static_cast<trical_wide_t>(0.0125) * kMaxW;
        cal.priv.moments[20] = kMaxW;
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 5. _prior_init: gradient2 == 0 for priv.quadric while prior gradient2 > 0 */
    {
        TRICAL_instance_t cal;
        const float p[3] = { 1.0f, 0.0f, 0.0f };
        const trical_wide_t ata[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        const trical_wide_t centre_p[3] = { 1, 0, 0 };

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        for (int i = 0; i < 20; i++) {
            _trical_moments_accumulate(cal.priv.moments, p);
        }
        /* Prior is unit sphere at origin (gradient2 > 0 at (1,0,0));
           current quadric is unit sphere centred at (1,0,0) (gradient2 == 0). */
        _trical_quadric_from_calibration(ata, centre_p, cal.priv.quadric);
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 6. Double mode: floor2 >= TRICAL_NOISE_FLOOR^2 and *weight < limit */
    if (!kWideIsFloat) {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        const trical_wide_t scale = static_cast<trical_wide_t>(5e12);
        for (int i = 0; i < TRICAL_NUM_MOMENTS; i++) {
            cal.priv.moments[i] *= scale;
        }
        cal.priv.noise_estimate = TRICAL_NOISE_FLOOR;
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 7. _regularisation: count < TRICAL_NOISE_MIN_COUNT && 4*noise^2 >= limit */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        TRICAL_noise_set(&cal, 0.1f); /* clamped to TRICAL_NOISE_INITIAL_MAX = 0.05 */
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 12);
        _trical_refit(&cal);
        EXPECT_TRUE(state_is_finite(cal));
    }
}

/*
Verify _smallest_eigenvector breakdown, _publish/_trical_republish guards,
_trical_refit unstarted/empty/zero-radius/zero-norm_t/failed-publish guards,
and weaker-prior noise-raise factorisation failure.
*/
/* @verifies REQ-FIT-002, REQ-FIT-015, REQ-FIT-016, REQ-FIT-017, CON-004 [robustness] */
TEST(Fit, RefitAndRepublishDefensivePaths) {
    /* 1. _trical_republish and _trical_refit on unstarted and empty instances */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        EXPECT_EQ(-1, _trical_republish(&cal));
        _trical_refit(&cal); /* !started */

        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        _trical_refit(&cal); /* started, count == 0 */

        /* started, invalid quadric -> _trical_republish fails */
        std::memset(cal.priv.quadric, 0, sizeof(cal.priv.quadric));
        EXPECT_EQ(-1, _trical_republish(&cal));
    }

    /* 2. _publish overflow on bias (positive, negative, NaN) and scale gain */
    {
        TRICAL_instance_t cal;
        const trical_wide_t ata[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        const trical_wide_t c_pos[3] = { 1, 0, 0 };
        const trical_wide_t c_neg[3] = { -1, 0, 0 };

        /* Positive bias > FLT_MAX */
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        _trical_quadric_from_calibration(ata, c_pos, cal.priv.quadric);
        cal.priv.origin[0] = 3e38f;
        cal.priv.scale = 3e38f;
        EXPECT_EQ(-1, _trical_republish(&cal));

        /* Negative bias < -FLT_MAX (covers _wide_isfloat >= -FLT_MAX false in double) */
        _trical_quadric_from_calibration(ata, c_neg, cal.priv.quadric);
        cal.priv.origin[0] = -3e38f;
        cal.priv.scale = 3e38f;
        EXPECT_EQ(-1, _trical_republish(&cal));

        /* NaN origin -> _wide_isfloat !_wide_isfinite false in double */
        cal.priv.origin[0] = kNaNF;
        cal.priv.scale = 1.0f;
        EXPECT_EQ(-1, _trical_republish(&cal));

        /* Scale gain overflow in _publish via _trical_refit (covers refit L1929 F) */
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 25);
        cal.field_norm = TRICAL_NORM_MAX;
        cal.priv.scale = 1e-30f;
        _trical_refit(&cal);
        EXPECT_EQ(0.0f, cal.priv.fit_gate);
    }

    /* 3. _smallest_eigenvector breakdown: norm == 0 (underflow) and norm == +Inf (overflow),
          also covering probe _smallest_eigenvector < 0 in _fit_step */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 25);

        /* Underflow: tiny-scaled valid quadric -> _dot10(y, y) underflows to 0 */
        TRICAL_instance_t tiny = cal;
        const trical_wide_t s_tiny = kWideIsFloat
            ? static_cast<trical_wide_t>(1e-30f)
            : static_cast<trical_wide_t>(1e-200);
        for (int i = 0; i < 10; i++) {
            tiny.priv.quadric[i] *= s_tiny;
        }
        _trical_refit(&tiny);
        EXPECT_TRUE(state_is_finite(tiny));

        /* Overflow: huge-scaled valid quadric -> _dot10(y, y) overflows to +Inf */
        TRICAL_instance_t huge = cal;
        const trical_wide_t s_huge = kWideIsFloat
            ? static_cast<trical_wide_t>(1e25f)
            : static_cast<trical_wide_t>(1e200);
        for (int i = 0; i < 10; i++) {
            huge.priv.quadric[i] *= s_huge;
        }
        _trical_refit(&huge);
        EXPECT_TRUE(state_is_finite(huge));
    }

    /* 4. 20 identical zero points -> radius2 == 0, norm_t == 0, estimate == -1 */
    {
        TRICAL_instance_t cal;
        const float zero[3] = { 0.0f, 0.0f, 0.0f };

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        for (int i = 0; i < 20; i++) {
            _trical_moments_accumulate(cal.priv.moments, zero);
        }
        _trical_refit(&cal);
        EXPECT_FLOAT_EQ(TRICAL_OUTLIER_RANGE * TRICAL_OUTLIER_RANGE,
                        cal.priv.data_range2);
        EXPECT_FLOAT_EQ(0.0f, cal.priv.noise_estimate);
    }

    /* 5. Noise-raise weaker-prior _factorise failure in _trical_refit */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        for (int i = 0; i < 40; i++) {
            const float z = 1.0f - 2.0f * (static_cast<float>(i) + 0.5f) / 40.0f;
            const float rad = std::sqrt(1.0f - z * z);
            const float phi = 2.3999632f * static_cast<float>(i);
            const float r = (i % 2 == 0) ? 1.35f : 0.65f;
            const float x[3] = {
                r * rad * std::cos(phi),
                r * rad * std::sin(phi),
                r * z
            };
            _trical_moments_accumulate(cal.priv.moments, x);
        }
        _trical_refit(&cal);
        _trical_refit(&cal);

        /* Make M[3,3] = 4*m[32]/cnt negative enough that full prior passes while
           weaker prior fails, while preserving positive fit on theta' M theta. */
        const trical_wide_t cnt = cal.priv.moments[0];
        const trical_wide_t sub = kWideIsFloat
            ? static_cast<trical_wide_t>(0.44f)
            : static_cast<trical_wide_t>(0.22);
        cal.priv.moments[32] -= sub * cnt;
        cal.priv.moments[20] += sub * cnt;
        cal.priv.moments[30] += sub * cnt;
        cal.priv.moments[34] += sub * cnt;
        cal.priv.noise_estimate = 0.05f;
        cal.priv.shift = 5.0f;
        _trical_refit(&cal);

        /* Second refit starts at settled theta (overlap ~ 1.0, change < 1e-8)
           and enters the noise-raise branch where weaker-prior _factorise fails. */
        cal.priv.noise_estimate = 0.05f;
        cal.priv.shift = 5.0f;
        _trical_refit(&cal);
        EXPECT_FLOAT_EQ(0.05f, cal.priv.noise_estimate);
        EXPECT_TRUE(state_is_finite(cal));
    }

    /* 6. Factorisation budget exhaustion across repeated _fit_step calls
          (covers _factorise *budget == 0 exit, _fit_step *budget == 0 guard,
          and second _fit_step failure return in _trical_refit). */
    {
        TRICAL_instance_t cal;
        const float radius = 2.0f;
        const float ang = kWideIsFloat ? 0.50f : 0.45f;
        const trical_wide_t cx = kWideIsFloat
            ? static_cast<trical_wide_t>(3.0f)
            : static_cast<trical_wide_t>(-1.5);
        const float noise = kWideIsFloat ? 0.02f : 0.03f;
        const trical_wide_t sub = kWideIsFloat
            ? static_cast<trical_wide_t>(0.08f)
            : static_cast<trical_wide_t>(0.065);
        const trical_wide_t ata[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };
        const trical_wide_t c_init[3] = { cx, 0, 0 };

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        for (int i = 0; i < 40; i++) {
            const float u = (static_cast<float>(i) + 0.5f) / 40.0f;
            const float th = ang * std::sqrt(u);
            const float ph = 2.3999632f * static_cast<float>(i);
            const float x[3] = {
                radius * (1.0f - std::cos(th)),
                radius * std::sin(th) * std::cos(ph),
                radius * std::sin(th) * std::sin(ph)
            };
            _trical_moments_accumulate(cal.priv.moments, x);
        }
        cal.priv.moments[32] -= sub * cal.priv.moments[0];
        _trical_quadric_from_calibration(ata, c_init, cal.priv.quadric);
        cal.priv.noise_estimate = noise;
        cal.priv.shift = 0.0f;

        const float shift_before = cal.priv.shift;
        _trical_refit(&cal);
        /* Second _fit_step exhausted budget and returned early before writing shift */
        EXPECT_FLOAT_EQ(shift_before, cal.priv.shift);
        EXPECT_TRUE(state_is_finite(cal));
    }
}

/*
Verify _trical_variance fallback, guard, axis-ratio boundary, overflow,
result-clamping, and NaN result preservation paths.
*/
/* @verifies REQ-API-008, REQ-API-010, REQ-FIT-018, REQ-FIT-019, REQ-FIT-020 [robustness] */
TEST(Fit, VarianceDefensivePaths) {
    float var[TRICAL_STATE_DIM];

    /* 1. Default variance fallback guards: units2 == 0, units2 == +Inf, bias/units2 == +Inf */
    {
        TRICAL_instance_t cal;

        /* units2 == 0 */
        TRICAL_init(&cal);
        cal.state[3] = cal.state[7] = cal.state[11] = -1.0f;
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));

        /* units2 == +Inf */
        TRICAL_init(&cal);
        cal.state[3] = 1e25f;
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));

        /* units2 finite & > 0, bias/units2 == +Inf (and bias == +Inf) */
        TRICAL_init(&cal);
        cal.field_norm = 1e25f;
        _trical_variance(&cal, var);
        EXPECT_FLOAT_EQ(1e-2f, var[0]);
    }

    /* 2. Started with count >= 1, but state != published -> returns fallback */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.state[0] = 0.5f;
        _trical_variance(&cal, var);
        EXPECT_FLOAT_EQ(1e-2f, var[0]);
    }

    /* 3. _factorise fails (priv.shift >= TRICAL_SHIFT_MAX) */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.priv.shift = 2.0f;
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));
    }

    /* 4. _prior_init & _factorise succeed, but _trical_quadric_to_calibration fails (needle) */
    {
        TRICAL_instance_t cal;
        const trical_wide_t ata_needle[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 0.01f };
        const trical_wide_t zero3[3] = { 0, 0, 0 };

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        _trical_quadric_from_calibration(ata_needle, zero3, cal.priv.quadric);
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));
    }

    /* 5. factor == +Inf (!(factor > 0) false, !_wide_isfinite(factor) true):
          scaling priv.quadric leaves _prior_init, _factorise, and calibration intact
          while overflowing norm_t = theta' N_T theta to +Inf. */
    {
        TRICAL_instance_t cal;
        const trical_wide_t q_scale = kWideIsFloat
            ? static_cast<trical_wide_t>(1e20f)
            : static_cast<trical_wide_t>(1e160);

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        for (int i = 0; i < 10; i++) {
            cal.priv.quadric[i] *= q_scale;
        }
        _trical_variance(&cal, var);
        EXPECT_FLOAT_EQ(1e-2f, var[0]);
    }

    /* 6. A quadric just inside the axis-ratio limit */
    {
        TRICAL_instance_t cal;
        const trical_wide_t ata_edge[9] = {
            1, 0, 0, 0, 1, 0, 0, 0,
            static_cast<trical_wide_t>(1.0 / 63.99)
        };
        const trical_wide_t zero3[3] = { 0, 0, 0 };

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        _trical_quadric_from_calibration(ata_edge, zero3, cal.priv.quadric);
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));
    }

    /* 7. Derivatives of the bias that are too large for the variance */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.priv.scale = 3e38f;
        _trical_variance(&cal, var);
        EXPECT_TRUE(std::isfinite(var[0]));
    }

    /* 8. result >= 0 && !_wide_isfloat(result) -> clamps variance[i] to FLT_MAX */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.priv.scale = 1e25f;
        cal.priv.noise_estimate = 0.05f;
        _trical_variance(&cal, var);
        EXPECT_FLOAT_EQ(FLT_MAX, var[0]);
    }

    /* 9. A direction that the measurements do not determine: exact dyadic
          cancellation of C[3,3] = -341/512 + 85/512 + 1/2 = 0 leaves a
          subnormal positive pivot 4 * lambda * tiny, so that the variances of
          components 8 and 10 overflow and are clamped, while that of the
          orthogonal component 3 stays below 1e-2f. */
    {
        TRICAL_instance_t cal;
        const trical_wide_t tiny = kWideIsFloat
            ? static_cast<trical_wide_t>(1e-41f)
            : static_cast<trical_wide_t>(1e-308);

        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        cal.priv.moments[0] = 4;
        cal.priv.moments[4] = 4;
        cal.priv.moments[7] = static_cast<trical_wide_t>(-4) * tiny;
        cal.priv.moments[9] = 0;
        cal.priv.moments[20] = 4;
        cal.priv.moments[30] = 4;
        cal.priv.moments[34] = 4;
        cal.priv.moments[23] = 1;
        cal.priv.moments[25] = 1;
        cal.priv.moments[32] = static_cast<trical_wide_t>(-341.0 / 512.0);
        cal.priv.noise_estimate = 0.03125f;
        cal.priv.shift = 0.5f;
        _trical_variance(&cal, var);
        EXPECT_LT(var[3], 1e-2f);
        EXPECT_FLOAT_EQ(FLT_MAX, var[8]);
        EXPECT_FLOAT_EQ(FLT_MAX, var[10]);
    }

    /* 10. value == NaN (value >= 0 false) leaves the nominal variance in place */
    {
        TRICAL_instance_t cal;
        TRICAL_init(&cal);
        ASSERT_EQ(0, _trical_start(&cal, nullptr));
        accumulate_unit_sphere(cal, 20);
        cal.state[4] = cal.priv.published[4] = kNaNF;
        _trical_variance(&cal, var);
        EXPECT_FLOAT_EQ(1e-2f, var[3]);
        EXPECT_LT(var[0], 1e-2f);
        EXPECT_LT(var[8], 1e-2f);
    }
}
