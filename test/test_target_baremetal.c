/*
Bare-metal C99 target verification suite for TRICAL.
Executed on both the host (via CTest) and QEMU Cortex-M7 (`mps2-an500`,
DIV_0_TRP=1, UNALIGN_TRP=1) by `sfwa-qa target-test`.
*/

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "TRICAL.h"
#include "linalg.h"

static TRICAL_instance_t g_cal;

static int fail(const char *expr, int line) {
    printf("[TRICAL-TARGET] FAIL line %d: %s\n", line, expr);
    return 1;
}

#define CHECK(expr) do { if (!(expr)) { return fail(#expr, __LINE__); } } while (0)

static float vec3_norm(const float v[3]) {
    return sqrtf(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

/* Deterministic LCG pseudo-random generator in [-1, 1] for repeatable target runs. */
static uint32_t g_rng = 0x12345678u;

static float next_unit(void) {
    g_rng = g_rng * 1664525u + 1013904223u;
    return (float)((int32_t)(g_rng >> 8) - 8388608) / 8388608.0f;
}

/* Generate raw reading B = A_inv * H + b + noise for known sensor parameters. */
static void make_reading(const float h[3], const float bias[3],
                         const float a_inv[9], float noise_amp, float out[3]) {
    unsigned int i;

    for (i = 0; i < 3; i++) {
        out[i] = a_inv[i * 3 + 0] * h[0] +
                 a_inv[i * 3 + 1] * h[1] +
                 a_inv[i * 3 + 2] * h[2] +
                 bias[i] + noise_amp * next_unit();
    }
}

/* @verifies REQ-API-001, REQ-API-002, REQ-API-004, REQ-API-005, REQ-API-006, REQ-API-007, REQ-API-008, REQ-API-009, REQ-API-011 [normal] (test_target_baremetal) */
static int test_init_and_settings(void) {
    float bias[3], scale[9], cal[3];
    const float raw[3] = { 1.0f, -2.0f, 3.0f };
    unsigned int i;

    TRICAL_init(&g_cal);
    CHECK(TRICAL_norm_get(&g_cal) == 1.0f);
    CHECK(TRICAL_noise_get(&g_cal) == 1e-6f);
    CHECK(TRICAL_noise_estimate_get(&g_cal) == 0.0f);
    CHECK(TRICAL_measurement_count_get(&g_cal) == 0u);

    TRICAL_estimate_get(&g_cal, bias, scale);
    for (i = 0; i < 3; i++) {
        CHECK(bias[i] == 0.0f);
    }
    for (i = 0; i < 9; i++) {
        CHECK(scale[i] == 0.0f);
    }

    TRICAL_norm_set(&g_cal, 50.0f);
    CHECK(TRICAL_norm_get(&g_cal) == 50.0f);
    TRICAL_noise_set(&g_cal, 0.25f);
    CHECK(TRICAL_noise_get(&g_cal) == 0.25f);

    /* Identity calibration and in-place aliasing */
    TRICAL_measurement_calibrate(&g_cal, raw, cal);
    CHECK(fabsf(cal[0] - 1.0f) < 1e-6f);
    CHECK(fabsf(cal[1] + 2.0f) < 1e-6f);
    CHECK(fabsf(cal[2] - 3.0f) < 1e-6f);

    TRICAL_measurement_calibrate(&g_cal, cal, cal);
    CHECK(fabsf(cal[0] - 1.0f) < 1e-6f);
    CHECK(fabsf(cal[1] + 2.0f) < 1e-6f);
    CHECK(fabsf(cal[2] - 3.0f) < 1e-6f);

    return 0;
}

/* Deterministic unit 3-vector on the unit sphere (no libm trig calls). */
static void next_direction(float u[3]) {
    float n2;

    do {
        u[0] = next_unit();
        u[1] = next_unit();
        u[2] = next_unit();
        n2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    } while (n2 < 0.04f || n2 > 1.0f);

    {
        const float inv = 1.0f / sqrtf(n2);
        u[0] *= inv;
        u[1] *= inv;
        u[2] *= inv;
    }
}

/*
The geometry of the admitted readings. After a full tumble it is positive
definite: they constrain all nine parameters. A gap in the readings takes
nothing away from it.
*/
/* @verifies REQ-API-012, REQ-API-013 [normal] (test_target_baremetal) */
static int check_information(void) {
    /* static, so as not to count towards the stack that is being measured */
    static float before[45], after[45];
    static trical_wide_t full[81];
    unsigned int admitted = 0u, admitted_after = 0u;
    unsigned int i, j;

    CHECK(TRICAL_information_get(&g_cal, NULL, before, &admitted) == 1);
    CHECK(admitted > 200u && admitted <= 240u);
    for (i = 0; i < 9; i++) {
        for (j = 0; j <= i; j++) {
            full[i * 9 + j] = (trical_wide_t)before[i * (i + 1) / 2 + j];
        }
    }
    CHECK(trical_cholesky(full, 9u) == 0);

    TRICAL_begin_session(&g_cal);
    CHECK(TRICAL_information_get(&g_cal, NULL, after, &admitted_after) == 1);
    CHECK(admitted_after == admitted);
    CHECK(memcmp(after, before, sizeof(after)) == 0);

    return 0;
}

/* @verifies REQ-API-003, REQ-API-010, REQ-EST-001, REQ-FIT-011, REQ-FIT-017, REQ-FIT-018, REQ-FIT-020, CON-001, CON-003 [normal] (test_target_baremetal) */
static int test_tumble_convergence_and_reference(void) {
    /*
    True sensor model: B = A_inv * H + bias, |H| = 50 uT.
    A_inv includes mild anisotropy and cross-axis misalignment.
    */
    const float field_norm = 50.0f;
    const float true_bias[3] = { 12.0f, -8.5f, 5.25f };
    const float true_a_inv[9] = {
        1.10f,  0.04f, -0.02f,
       -0.03f,  0.92f,  0.05f,
        0.02f, -0.04f,  1.06f
    };
    float bias[3], scale[9], bias_var[3], scale_var[9];
    float raw[3], cal[3];
    unsigned int k, i;

    TRICAL_init(&g_cal);
    TRICAL_norm_set(&g_cal, field_norm);
    TRICAL_noise_set(&g_cal, 0.2f);

    /* Full 3D sphere coverage with reference direction */
    for (k = 0; k < 240u; k++) {
        float ref[3], h[3];

        next_direction(ref);
        h[0] = field_norm * ref[0];
        h[1] = field_norm * ref[1];
        h[2] = field_norm * ref[2];

        make_reading(h, true_bias, true_a_inv, 0.1f, raw);
        TRICAL_estimate_update(&g_cal, raw, ref);
    }

    CHECK(TRICAL_measurement_count_get(&g_cal) == 240u);
    CHECK(TRICAL_noise_estimate_get(&g_cal) > 0.0f);
    CHECK(TRICAL_noise_estimate_get(&g_cal) < 1.0f);

    if (check_information() != 0) {
        return 1;
    }

    TRICAL_estimate_get_ext(&g_cal, bias, scale, bias_var, scale_var);
    for (i = 0; i < 3; i++) {
        CHECK(fabsf(bias[i] - true_bias[i]) < 0.5f);
        CHECK(isfinite(bias_var[i]) && bias_var[i] > 0.0f);
    }
    for (i = 0; i < 9; i++) {
        CHECK(isfinite(scale[i]));
        CHECK(isfinite(scale_var[i]) && scale_var[i] > 0.0f);
    }

    /* Calibrated measurements should align closely with true H */
    for (k = 0; k < 12u; k++) {
        float dir[3], h[3];
        float err = 0.0f;

        next_direction(dir);
        h[0] = field_norm * dir[0];
        h[1] = field_norm * dir[1];
        h[2] = field_norm * dir[2];

        make_reading(h, true_bias, true_a_inv, 0.0f, raw);
        TRICAL_measurement_calibrate(&g_cal, raw, cal);
        CHECK(fabsf(vec3_norm(cal) - field_norm) < 0.8f);
        for (i = 0; i < 3; i++) {
            const float d = cal[i] - h[i];
            err += d * d;
        }
        CHECK(sqrtf(err) < 1.5f);
    }

    /* Norm rescaling and reversibility */
    TRICAL_norm_set(&g_cal, 1.0f);
    CHECK(TRICAL_norm_get(&g_cal) == 1.0f);
    {
        const float h[3] = { field_norm, 0.0f, 0.0f };
        make_reading(h, true_bias, true_a_inv, 0.0f, raw);
        TRICAL_measurement_calibrate(&g_cal, raw, cal);
        CHECK(fabsf(vec3_norm(cal) - 1.0f) < 0.03f);
    }
    TRICAL_norm_set(&g_cal, field_norm);
    CHECK(TRICAL_norm_get(&g_cal) == field_norm);

    /* Reset discards learned estimate while preserving norm, noise, count */
    TRICAL_reset(&g_cal);
    CHECK(TRICAL_norm_get(&g_cal) == field_norm);
    CHECK(TRICAL_noise_get(&g_cal) == 0.2f);
    CHECK(TRICAL_measurement_count_get(&g_cal) == 240u);
    CHECK(TRICAL_noise_estimate_get(&g_cal) == 0.0f);

    return 0;
}

/* @verifies REQ-LA-001, REQ-LA-003, REQ-LA-004, REQ-LA-005, REQ-LA-006, REQ-EST-004, REQ-EST-007, CON-003 [normal, robustness] (test_target_baremetal) */
static int test_robustness_and_linalg_on_target(void) {
    const float bad_nan[3] = { NAN, 0.0f, 1.0f };
    const float bad_inf[3] = { 1.0f, INFINITY, 0.0f };
    const float glitch[3] = { 5000.0f, -5000.0f, 5000.0f };
    const float zero[3] = { 0.0f, 0.0f, 0.0f };
    float bias_before[3], scale_before[9], bias_after[3], scale_after[9];
    unsigned int i, k;

    TRICAL_init(&g_cal);
    TRICAL_norm_set(&g_cal, 1.0f);

    /* Non-finite measurements must be ignored without corrupting state or count */
    TRICAL_estimate_update(&g_cal, bad_nan, NULL);
    TRICAL_estimate_update(&g_cal, bad_inf, bad_nan);
    CHECK(TRICAL_measurement_count_get(&g_cal) == 0u);

    /* Valid points followed by isolated glitches */
    for (k = 0; k < 60u; k++) {
        float m[3];
        next_direction(m);
        TRICAL_estimate_update(&g_cal, m, NULL);
    }
    TRICAL_estimate_get(&g_cal, bias_before, scale_before);

    /* Inject isolated glitches and zero readings */
    TRICAL_estimate_update(&g_cal, glitch, NULL);
    TRICAL_estimate_update(&g_cal, zero, NULL);
    TRICAL_estimate_get(&g_cal, bias_after, scale_after);
    for (i = 0; i < 3; i++) {
        CHECK(isfinite(bias_after[i]));
        CHECK(fabsf(bias_after[i] - bias_before[i]) < 0.05f);
    }
    for (i = 0; i < 9; i++) {
        CHECK(isfinite(scale_after[i]));
        CHECK(fabsf(scale_after[i] - scale_before[i]) < 0.05f);
    }

    /* Direct linalg kernel checks on target FPU */
    {
        trical_wide_t spd[9] = {
            4, 2, 1,
            2, 5, 2,
            1, 2, 6
        };
        trical_wide_t rhs[3] = { 7, 9, 9 };
        trical_wide_t sym[9] = {
            3, 1, 0,
            1, 3, 1,
            0, 1, 3
        };
        trical_wide_t w[3], v[9];
        trical_wide_t det;

        det = trical_det3(spd);
        CHECK(fabs((double)det - 83.0) < 1e-4);

        CHECK(trical_cholesky(spd, 3u) == 0);
        trical_cholesky_solve(spd, 3u, rhs);
        CHECK(fabs((double)rhs[0] - 1.0) < 1e-4);
        CHECK(fabs((double)rhs[1] - 1.0) < 1e-4);
        CHECK(fabs((double)rhs[2] - 1.0) < 1e-4);

        trical_eigen_sym3(sym, w, v);
        CHECK(fabs((double)(w[0] + w[1] + w[2]) - 9.0) < 1e-4);
        CHECK(fabs((double)trical_det3(v)) > 0.999);
    }

    return 0;
}

int main(void) {
    if (test_init_and_settings() != 0) {
        return 1;
    }
    if (test_tumble_convergence_and_reference() != 0) {
        return 2;
    }
    if (test_robustness_and_linalg_on_target() != 0) {
        return 3;
    }
    printf("[TRICAL-TARGET] PASS: all bare-metal checks passed.\n");
    return 0;
}
