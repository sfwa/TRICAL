/*
Copyright (C) 2013 Ben Dyer

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include <assert.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

#include "TRICAL.h"
#include "fit.h"
#include "linalg.h"

/*
A bit about the formulation in this file. The main references are
[1]: Kanatani, "Overviews of Optimization Techniques for Geometric
     Estimation", Mem. Fac. Eng. Okayama Univ. 47 (2013)
[2]: Markovsky, Kukush & Van Huffel, "Consistent least squares fitting of
     ellipsoids", Numer. Math. 98 (2004)
[3]: Taubin, "Estimation of planar curves, surfaces, and nonplanar space
     curves defined by implicit equations...", IEEE PAMI 13 (1991)
[4]: Vasconcelos et al., "Geometric approach to strapdown magnetometer
     calibration in sensor frame", IEEE TAES 47 (2011)
[5]: Markley, "Attitude determination using vector observations and the
     singular value decomposition", J. Astronaut. Sci. 36 (1988)

A sensor reading B is related to the field H in the sensor frame by
B = (I + D)^-1 H + b + noise. |H| is known (the field norm), so the readings
lie on an ellipsoid, which determines b and the symmetric positive definite
part of (I + D) -- everything except a rotation ([4]).

Working in normalised coordinates x = (B - origin) / scale, the ellipsoid is
the zero set of a quadric

    F(x) = x' G x + 2 q' x + q0 = xi(x) . theta
    xi(x) = (xx, yy, zz, 2yz, 2xz, 2xy, 2x, 2y, 2z, 1)
    theta = (G11, G22, G33, G23, G13, G12, q1, q2, q3, q0)

which is linear in theta. Everything a least-squares fit of theta needs is
the moment matrix M = sum xi xi', whose entries are sums of monomials of x of
degree <= 4: 35 running sums, however many readings there are. That is all
TRICAL stores, so adding a reading costs a few dozen multiply-adds, and the
sums do not depend on the order of the readings or on any estimate that was
current when they arrived.

Minimising theta' M theta alone is biased, because the noise in x is squared
by xi: E[M] = M_true + s^2 N + O(s^4), where s is the noise standard
deviation and N is known in terms of the data ([1], sec. 4.2-4.4). So
instead of the smallest eigenvector of M we want the one of the generalised
problem

    M theta = lambda N theta

which removes the bias (correcting least squares in this way is what makes
it consistent, [2]); the eigenvalue lambda is then an estimate of s^2. With
N = sum J J' (J the Jacobian of xi) this is Taubin's method [3], which
normalises the algebraic distance F by its gradient to approximate the
geometric distance: theta' M theta / theta' N theta is the mean squared
distance of the readings from the ellipsoid. Adding the term 2 S[xi e'],
which accounts for the bias of xi itself (E[xi] = xi_true + s^2 e), gives the
leading part of the "hyper-accurate" normalisation of [1], correct to second
order in the noise. Its accuracy matches a maximum-likelihood fit (see
test/test_accuracy.cpp).

The problem is solved in the form in which the "renormalisation" method was
first given ([1], sec. 4.2 and its footnote): theta is the eigenvector for
the smallest eigenvalue of M - lambda N, where lambda is the Rayleigh
quotient theta' M theta / theta' N theta of the previous solution. That
iteration converges quickly, and since the fit is refreshed as readings
arrive, each refit normally takes just one step of it.

Where the readings do not determine the ellipsoid (few readings, a sensor at
rest, motion about one axis only) the problem is ill-posed, so a prior holds
theta to the initial estimate: a positive semi-definite matrix w Q is added
to M - lambda N, which penalises differences from the initial scale factors
and, less firmly, from the initial bias (see _prior_t below). That is an
ordinary eigenproblem still. Its weight w is in proportion to s^2, for which
the estimate above is used, so the prior gives way to the readings at the
rate that their noise warrants -- and it is much the greater while the
readings do not contradict the initial estimate, since noise would otherwise
push about whatever they leave undetermined (see _regularisation).

The rotation that the ellipsoid leaves open is taken to be the identity (so
that D is symmetric) unless reference directions are supplied, in which case
it is the solution of Wahba's problem [5] for the pairs (reference direction,
calibrated reading). That only needs the sums of f x' and of f, where f is
the reference direction, so it is likewise independent of the order of the
readings and always consistent with the current ellipsoid.
*/

#if TRICAL_WIDE_IS_FLOAT
#define TRICAL_WIDE_EPSILON ((trical_wide_t)FLT_EPSILON)
#else
#define TRICAL_WIDE_EPSILON ((trical_wide_t)DBL_EPSILON)
#endif

/* Tables generated by tools/gen_tables.py */

/* index of the monomial that is the product of quadric basis terms i, j */
static const unsigned char TRICAL_M_INDEX[10][10] = {
    { 20u, 23u, 25u, 24u, 22u, 21u, 10u, 11u, 12u,  4u },
    { 23u, 30u, 32u, 31u, 27u, 26u, 13u, 16u, 17u,  7u },
    { 25u, 32u, 34u, 33u, 29u, 28u, 15u, 18u, 19u,  9u },
    { 24u, 31u, 33u, 32u, 28u, 27u, 14u, 17u, 18u,  8u },
    { 22u, 27u, 29u, 28u, 25u, 24u, 12u, 14u, 15u,  6u },
    { 21u, 26u, 28u, 27u, 24u, 23u, 11u, 13u, 14u,  5u },
    { 10u, 13u, 15u, 14u, 12u, 11u,  4u,  5u,  6u,  1u },
    { 11u, 16u, 18u, 17u, 14u, 13u,  5u,  7u,  8u,  2u },
    { 12u, 17u, 19u, 18u, 15u, 14u,  6u,  8u,  9u,  3u },
    {  4u,  7u,  9u,  8u,  6u,  5u,  1u,  2u,  3u,  0u },
};

/* integer coefficient of quadric basis term i */
static const unsigned char TRICAL_XI_COEF[10] = {
    1u, 1u, 1u, 2u, 2u, 2u, 2u, 2u, 2u, 1u
};

/*
True if `x` is neither infinite nor NaN. These work on the bit pattern, so
that they cannot be optimised away by compilers told to assume finite
arithmetic.
*/
/* @implements REQ-FIT-002 */
static int _float_isfinite(float x) {
    uint32_t bits;

    (void)memcpy((void *)&bits, (const void *)&x, sizeof(bits));
    return ((bits & 0x7f800000u) != 0x7f800000u) ? 1 : 0;
}

/* @implements REQ-FIT-002, CON-004 */
static int _wide_isfinite(trical_wide_t x) {
#if TRICAL_WIDE_IS_FLOAT
    return _float_isfinite((float)x);
#else
    const double value = (double)x;
    uint64_t bits;

    (void)memcpy((void *)&bits, (const void *)&value, sizeof(bits));
    return (((bits >> 52u) & (uint64_t)0x7ffu) != (uint64_t)0x7ffu) ? 1 : 0;
#endif
}

/* True if `x` is a number that can be converted to single precision. */
/* @implements REQ-FIT-002, CON-004 */
static int _wide_isfloat(trical_wide_t x) {
#if TRICAL_WIDE_IS_FLOAT
    return _wide_isfinite(x);
#else
    return ((_wide_isfinite(x) != 0) && (x <= (trical_wide_t)FLT_MAX) &&
            (x >= -(trical_wide_t)FLT_MAX)) ? 1 : 0;
#endif
}

/* Widen a single-precision value (e.g. a hot-path product) to trical_wide_t. */
/* @implements REQ-FIT-003 */
static inline trical_wide_t _widen_f(float value) {
    return (trical_wide_t)value;
}

#if TRICAL_NO_LIBM
#if !TRICAL_HAVE_HW_SQRTF
/*
Portable IEEE-754 single-precision square root (no <math.h> / libm).
Uses unsigned bit-pattern classification, cold subnormal scaling, minimax
seed 0x1fbb8000u, and two Heron iterations (max relative error 2.54e-7,
<= 3 ULP across all finite positive normal and subnormal floats).
*/
/* @implements REQ-LA-002, CON-001, CON-004 */
float _trical_sqrtf(float x) {
    uint32_t bits;
    float result;

    (void)memcpy((void *)&bits, (const void *)&x, sizeof(bits));
    if ((bits - 1u) >= 0x7f7fffffu) {
        if ((bits & 0x7fffffffu) == 0u) {
            result = x;
        } else if (bits == 0x7f800000u) {
            result = x;
        } else {
            bits = 0x7fc00000u;
            (void)memcpy((void *)&result, (const void *)&bits, sizeof(result));
        }
    } else {
        const int subnormal = (bits < 0x00800000u) ? 1 : 0;
        float vx = x;
        float g;

        if (subnormal != 0) {
            vx *= 16777216.0f;
            (void)memcpy((void *)&bits, (const void *)&vx, sizeof(bits));
        }
        bits = (bits >> 1u) + 0x1fbb8000u;
        (void)memcpy((void *)&g, (const void *)&bits, sizeof(g));
        g = 0.5f * (g + (vx / g));
        g = 0.5f * (g + (vx / g));
        if (subnormal != 0) {
            g *= (1.0f / 4096.0f);
        }
        result = g;
    }

    return result;
}

/*
Portable IEEE-754 single-precision reciprocal square root (no <math.h> / libm).
Division-free residual-form Newton-Raphson from seed 0x5f375a86u (three
iterations, associative `(x * y) * y` to avoid underflow/overflow across the
full IEEE-754 range; max relative error 7.44e-8, <= 1 ULP, exact on powers
of 4).
*/
/* @implements REQ-LA-002, CON-001, CON-004 */
float _trical_rsqrtf(float x) {
    uint32_t bits;
    float result;

    (void)memcpy((void *)&bits, (const void *)&x, sizeof(bits));
    if ((bits - 1u) >= 0x7f7fffffu) {
        if ((bits & 0x7fffffffu) == 0u) {
            bits |= 0x7f800000u;
            (void)memcpy((void *)&result, (const void *)&bits, sizeof(result));
        } else if (bits == 0x7f800000u) {
            result = 0.0f;
        } else {
            bits = 0x7fc00000u;
            (void)memcpy((void *)&result, (const void *)&bits, sizeof(result));
        }
    } else {
        const int subnormal = (bits < 0x00800000u) ? 1 : 0;
        float vx = x;
        float y;
        unsigned int i;

        if (subnormal != 0) {
            vx *= 16777216.0f;
            (void)memcpy((void *)&bits, (const void *)&vx, sizeof(bits));
        }
        bits = 0x5f375a86u - (bits >> 1u);
        (void)memcpy((void *)&y, (const void *)&bits, sizeof(y));
        for (i = 0u; i < 3u; i++) {
            y += (0.5f * y) * (1.0f - ((vx * y) * y));
        }
        if (subnormal != 0) {
            y *= 4096.0f;
        }
        result = y;
    }

    return result;
}
#endif

#if !TRICAL_WIDE_IS_FLOAT && !TRICAL_HAVE_HW_SQRTD
/*
Portable IEEE-754 double-precision square root (no <math.h> / libm).
Uses unsigned bit-pattern classification, cold subnormal scaling, bit-level
exponent halving, and four Heron iterations (<= 1 ULP across all finite
positive normal and subnormal doubles).
*/
/* @implements REQ-LA-002, CON-001, CON-004 */
double _trical_sqrtd(double x) {
    uint64_t bits;
    double result;

    (void)memcpy((void *)&bits, (const void *)&x, sizeof(bits));
    if ((bits - (uint64_t)1u) >= (((uint64_t)0x7fefffffu << 32u) |
                                   (uint64_t)0xffffffffu)) {
        if ((bits & (((uint64_t)0x7fffffffu << 32u) |
                     (uint64_t)0xffffffffu)) == (uint64_t)0u) {
            result = x;
        } else if (bits == ((uint64_t)0x7ff00000u << 32u)) {
            result = x;
        } else {
            bits = (uint64_t)0x7ff80000u << 32u;
            (void)memcpy((void *)&result, (const void *)&bits, sizeof(result));
        }
    } else {
        const int subnormal = (bits < ((uint64_t)0x00100000u << 32u)) ? 1 : 0;
        double vx = x;
        double g;

        if (subnormal != 0) {
            vx *= 18014398509481984.0;
            (void)memcpy((void *)&bits, (const void *)&vx, sizeof(bits));
        }
        bits = (bits >> 1u) + ((uint64_t)0x1ff80000u << 32u);
        (void)memcpy((void *)&g, (const void *)&bits, sizeof(g));
        g = 0.5 * (g + (vx / g));
        g = 0.5 * (g + (vx / g));
        g = 0.5 * (g + (vx / g));
        g = 0.5 * (g + (vx / g));
        if (subnormal != 0) {
            g *= (1.0 / 134217728.0);
        }
        result = g;
    }

    return result;
}
#endif
#endif

/* @implements REQ-FIT-002 */
static trical_wide_t _dot10(const trical_wide_t a[10],
const trical_wide_t b[10]) {
    trical_wide_t s = (trical_wide_t)0.0;
    unsigned int i;

    for (i = 0u; i < 10u; i++) {
        s += a[i] * b[i];
    }

    return s;
}

/* c = a b for 3x3 matrices; c must not alias a or b */
/* @implements REQ-FIT-002 */
static void _mul33(const trical_wide_t a[9], const trical_wide_t b[9],
trical_wide_t c[9]) {
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        for (j = 0u; j < 3u; j++) {
            c[row + j] = (a[row] * b[j]) +
                         (a[row + 1u] * b[3u + j]) +
                         (a[row + 2u] * b[6u + j]);
        }
    }
}

/* out = v diag(d) v^T for the 3x3 matrix v; exactly symmetric */
/* @implements REQ-FIT-002 */
static void _similarity3(const trical_wide_t v[9], const trical_wide_t d[3],
trical_wide_t out[9]) {
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 3u; i++) {
        const unsigned int ri = i * 3u;

        for (j = i; j < 3u; j++) {
            const unsigned int rj = j * 3u;

            out[ri + j] = (v[ri] * d[0] * v[rj]) +
                          (v[ri + 1u] * d[1] * v[rj + 1u]) +
                          (v[ri + 2u] * d[2] * v[rj + 2u]);
            out[rj + i] = out[ri + j];
        }
    }
}

/*
_trical_moments_accumulate
Adds the 35 monomials of degree <= 4 of the normalised measurement `x` to
`sums`. The products are formed in single precision.
*/
/* @implements REQ-FIT-001, REQ-FIT-003 */
void _trical_moments_accumulate(trical_wide_t sums[TRICAL_NUM_MOMENTS],
const float v[3]) {
    const float x = v[0];
    const float y = v[1];
    const float z = v[2];
    const float xx = x * x;
    const float xy = x * y;
    const float xz = x * z;
    const float yy = y * y;
    const float yz = y * z;
    const float zz = z * z;
    trical_wide_t *s = sums;

    s[0] += (trical_wide_t)1.0;

    s[1] += (trical_wide_t)x;
    s[2] += (trical_wide_t)y;
    s[3] += (trical_wide_t)z;

    s[4] += (trical_wide_t)xx;
    s[5] += (trical_wide_t)xy;
    s[6] += (trical_wide_t)xz;
    s[7] += (trical_wide_t)yy;
    s[8] += (trical_wide_t)yz;
    s[9] += (trical_wide_t)zz;

    s[10] += _widen_f(xx * x);
    s[11] += _widen_f(xx * y);
    s[12] += _widen_f(xx * z);
    s[13] += _widen_f(x * yy);
    s[14] += _widen_f(xy * z);
    s[15] += _widen_f(x * zz);
    s[16] += _widen_f(yy * y);
    s[17] += _widen_f(yy * z);
    s[18] += _widen_f(y * zz);
    s[19] += _widen_f(zz * z);

    s[20] += _widen_f(xx * xx);
    s[21] += _widen_f(xx * xy);
    s[22] += _widen_f(xx * xz);
    s[23] += _widen_f(xx * yy);
    s[24] += _widen_f(xx * yz);
    s[25] += _widen_f(xx * zz);
    s[26] += _widen_f(xy * yy);
    s[27] += _widen_f(xy * yz);
    s[28] += _widen_f(xy * zz);
    s[29] += _widen_f(xz * zz);
    s[30] += _widen_f(yy * yy);
    s[31] += _widen_f(yy * yz);
    s[32] += _widen_f(yy * zz);
    s[33] += _widen_f(yz * zz);
    s[34] += _widen_f(zz * zz);
}

/*
_trical_moments_shift
Converts sums of monomials of x to sums of monomials of (x - delta), by
expanding each (x - delta)^a (y - delta)^b (z - delta)^c binomially.
*/
/* @implements REQ-FIT-001, REQ-FIT-004 */
void _trical_moments_shift(trical_wide_t sums[TRICAL_NUM_MOMENTS],
const trical_wide_t delta[3]) {
    /* exponents (a, b, c) of monomial k = x^a y^b z^c */
    static const unsigned char mono_exp[TRICAL_NUM_MOMENTS][3] = {
        { 0u, 0u, 0u },
        { 1u, 0u, 0u },
        { 0u, 1u, 0u },
        { 0u, 0u, 1u },
        { 2u, 0u, 0u },
        { 1u, 1u, 0u },
        { 1u, 0u, 1u },
        { 0u, 2u, 0u },
        { 0u, 1u, 1u },
        { 0u, 0u, 2u },
        { 3u, 0u, 0u },
        { 2u, 1u, 0u },
        { 2u, 0u, 1u },
        { 1u, 2u, 0u },
        { 1u, 1u, 1u },
        { 1u, 0u, 2u },
        { 0u, 3u, 0u },
        { 0u, 2u, 1u },
        { 0u, 1u, 2u },
        { 0u, 0u, 3u },
        { 4u, 0u, 0u },
        { 3u, 1u, 0u },
        { 3u, 0u, 1u },
        { 2u, 2u, 0u },
        { 2u, 1u, 1u },
        { 2u, 0u, 2u },
        { 1u, 3u, 0u },
        { 1u, 2u, 1u },
        { 1u, 1u, 2u },
        { 1u, 0u, 3u },
        { 0u, 4u, 0u },
        { 0u, 3u, 1u },
        { 0u, 2u, 2u },
        { 0u, 1u, 3u },
        { 0u, 0u, 4u },
    };
    /* index of monomial x^a y^b z^c for a + b + c <= 4 (255 otherwise) */
    static const unsigned char mono_index[5][5][5] = {
        {
            {   0u,   3u,   9u,  19u,  34u },
            {   2u,   8u,  18u,  33u, 255u },
            {   7u,  17u,  32u, 255u, 255u },
            {  16u,  31u, 255u, 255u, 255u },
            {  30u, 255u, 255u, 255u, 255u },
        },
        {
            {   1u,   6u,  15u,  29u, 255u },
            {   5u,  14u,  28u, 255u, 255u },
            {  13u,  27u, 255u, 255u, 255u },
            {  26u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
        },
        {
            {   4u,  12u,  25u, 255u, 255u },
            {  11u,  24u, 255u, 255u, 255u },
            {  23u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
        },
        {
            {  10u,  22u, 255u, 255u, 255u },
            {  21u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
        },
        {
            {  20u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
            { 255u, 255u, 255u, 255u, 255u },
        },
    };
    static const unsigned char binomial[5][5] = {
        { 1u, 0u, 0u, 0u, 0u },
        { 1u, 1u, 0u, 0u, 0u },
        { 1u, 2u, 1u, 0u, 0u },
        { 1u, 3u, 3u, 1u, 0u },
        { 1u, 4u, 6u, 4u, 1u }
    };
    trical_wide_t power[3][5];
    trical_wide_t out[TRICAL_NUM_MOMENTS];
    unsigned int i;
    unsigned int k;

    assert((sums != NULL) && (delta != NULL));

    /* power[i][k] = (-delta[i])^k */
    for (i = 0u; i < 3u; i++) {
        power[i][0] = (trical_wide_t)1.0;
        for (k = 1u; k < 5u; k++) {
            power[i][k] = -power[i][k - 1u] * delta[i];
        }
    }

    for (k = 0u; k < (unsigned int)TRICAL_NUM_MOMENTS; k++) {
        const unsigned int a = mono_exp[k][0];
        const unsigned int b = mono_exp[k][1];
        const unsigned int c = mono_exp[k][2];
        trical_wide_t acc = (trical_wide_t)0.0;
        unsigned int p;
        unsigned int q;
        unsigned int r;

        for (p = 0u; p <= a; p++) {
            for (q = 0u; q <= b; q++) {
                for (r = 0u; r <= c; r++) {
                    const unsigned int count =
                        (unsigned int)binomial[a][p] *
                        (unsigned int)binomial[b][q] *
                        (unsigned int)binomial[c][r];

                    acc += (trical_wide_t)count * power[0][a - p] *
                           power[1][b - q] * power[2][c - r] *
                           sums[mono_index[p][q][r]];
                }
            }
        }
        out[k] = acc;
    }

    (void)memcpy(sums, out, sizeof(out));
}

/*
_trical_basis_mean
Writes to `xi` the mean of the quadric basis
xi = (xx, yy, zz, 2yz, 2xz, 2xy, 2x, 2y, 2z, 1) over the measurements, from
the monomial sums.
*/
/* @implements REQ-FIT-001, REQ-FIT-005 */
void _trical_basis_mean(const trical_wide_t sums[TRICAL_NUM_MOMENTS],
trical_wide_t xi[10]) {
    trical_wide_t scale;
    unsigned int i;

    assert((sums != NULL) && (xi != NULL));
    scale = (trical_wide_t)1.0 / sums[0];

    for (i = 0u; i < 10u; i++) {
        xi[i] = (trical_wide_t)TRICAL_XI_COEF[i] *
                sums[TRICAL_M_INDEX[i][9]] * scale;
    }
}

/*
_trical_moment_product
y = M theta, where M = E[xi xi^T] is the mean moment matrix of the quadric
basis. Its entries are monomial sums (with small integer coefficients), so
the matrix itself is never formed.
*/
/* @implements REQ-FIT-001, REQ-FIT-005 */
void _trical_moment_product(const trical_wide_t sums[TRICAL_NUM_MOMENTS],
const trical_wide_t theta[10], trical_wide_t y[10]) {
    trical_wide_t scale;
    trical_wide_t scaled[10];
    unsigned int i;
    unsigned int j;

    assert((sums != NULL) && (theta != NULL) && (y != NULL));
    scale = (trical_wide_t)1.0 / sums[0];

    for (j = 0u; j < 10u; j++) {
        scaled[j] = (trical_wide_t)TRICAL_XI_COEF[j] * theta[j];
    }
    for (i = 0u; i < 10u; i++) {
        const unsigned char *index = TRICAL_M_INDEX[i];
        trical_wide_t s = (trical_wide_t)0.0;

        for (j = 0u; j < 10u; j++) {
            s += sums[index[j]] * scaled[j];
        }
        y[i] = (trical_wide_t)TRICAL_XI_COEF[i] * s * scale;
    }
}

/*
Write one row of B, J = B xi, where xi is the quadric basis of the raw
normalised coordinates. Each Jacobian entry is a product of two affine
forms selected from (x,y,z,-1) in calibrated coordinates. Generate rows
as needed instead of storing B or the dense moment matrix.
*/
/* @implements REQ-API-013 */
static void _information_row(const trical_wide_t affine[16],
unsigned int row, trical_wide_t out[10]) {
    static const unsigned char factors[9][2] = {
        {0u, 3u}, {1u, 3u}, {2u, 3u}, {0u, 0u}, {1u, 1u},
        {2u, 2u}, {0u, 1u}, {1u, 2u}, {2u, 0u}
    };
    const trical_wide_t *a = &affine[4u * factors[row][0]];
    const trical_wide_t *b = &affine[4u * factors[row][1]];
    const trical_wide_t k = (row < 6u) ? (trical_wide_t)1 : (trical_wide_t)2;
    const trical_wide_t half = (trical_wide_t)0.5 * k;
    unsigned int i;

    /* xi = (xx, yy, zz, 2yz, 2xz, 2xy, 2x, 2y, 2z, 1). */
    for (i = 0u; i < 3u; i++) {
        out[i] = k * a[i] * b[i];
        out[6u + i] = half * (a[i] * b[3] + a[3] * b[i]);
    }
    out[3] = half * (a[1] * b[2] + a[2] * b[1]);
    out[4] = half * (a[0] * b[2] + a[2] * b[0]);
    out[5] = half * (a[0] * b[1] + a[1] * b[0]);
    out[9] = k * a[3] * b[3];
}

/* @implements REQ-API-013 */
static int _information_project(const TRICAL_instance_t *instance,
const float linearization[TRICAL_STATE_DIM], float information[45]) {
    trical_wide_t affine[16] = {0};
    trical_wide_t row[10];
    trical_wide_t product[10];
    const float *state;
    trical_wide_t inv_norm;
    unsigned int i;
    unsigned int j;
    unsigned int index = 0u;
    int ok = 1;

    state = (linearization != NULL) ? linearization : instance->state;
    inv_norm = (trical_wide_t)1 / (trical_wide_t)instance->field_norm;
    /* q = (I+D) (scale * raw_normalised + origin - b) / field_norm. */
    for (i = 0u; i < 3u; i++) {
        for (j = 0u; j < 3u; j++) {
            const trical_wide_t a = inv_norm *
                ((trical_wide_t)state[3u + 3u * i + j] +
                 ((i == j) ? (trical_wide_t)1 : (trical_wide_t)0));
            affine[4u * i + j] = a * (trical_wide_t)instance->priv.scale;
            affine[4u * i + 3u] += a *
                ((trical_wide_t)instance->priv.origin[j] - (trical_wide_t)state[j]);
        }
    }
    affine[15] = (trical_wide_t)-1;
    /* B E[xi xi'] B', packed by rows. */
    for (i = 0u; i < 9u; i++) {
        _information_row(affine, i, row);
        _trical_moment_product(instance->priv.moments, row, product);
        for (j = 0u; j <= i; j++) {
            trical_wide_t entry;
            _information_row(affine, j, row);
            entry = _dot10(row, product);
            if (_wide_isfloat(entry) == 0) {
                ok = 0;
                break;
            }
            information[index] = (float)entry;
            index++;
        }
        if (ok == 0) {
            break;
        }
    }
    return ok;
}

/* @implements REQ-API-008, REQ-API-013 */
int TRICAL_information_get(const TRICAL_instance_t *instance,
const float linearization[TRICAL_STATE_DIM], float information[45],
unsigned int *admitted) {
    unsigned int weight = 0u;
    int ok = 0;

    if ((instance != NULL) && (information != NULL) &&
            (instance->priv.started != 0u) &&
            (_float_isfinite(instance->field_norm) != 0) &&
            (instance->field_norm >= TRICAL_NORM_MIN) &&
            (instance->field_norm <= TRICAL_NORM_MAX)) {
        const trical_wide_t count = instance->priv.moments[0];

        if ((_wide_isfinite(count) != 0) && (count >= (trical_wide_t)1)) {
            ok = _information_project(instance, linearization, information);
            if (ok != 0) {
                weight = (count >= (trical_wide_t)UINT_MAX) ?
                         UINT_MAX : (unsigned int)count;
            }
        }
    }
    if (admitted != NULL) {
        *admitted = weight;
    }
    return ok;
}

/*
The Taubin normalisation matrix N_T = E[J J^T], where J is the Jacobian of
xi with respect to x. The rows of J are
    xx: (2x, 0, 0)    yy: (0, 2y, 0)    zz: (0, 0, 2z)
    2yz: (0, 2z, 2y)  2xz: (2z, 0, 2x)  2xy: (2y, 2x, 0)
    2x: (2, 0, 0)     2y: (0, 2, 0)     2z: (0, 0, 2)     1: (0, 0, 0)
so the entries of J J^T are (multiples of) first and second moments of x,
i.e. of elements of the mean of xi. Each row here is one term of the upper
triangle: { row, column, element of the mean of xi, coefficient }.
*/
static const unsigned char TRICAL_N_TERMS[30][4] = {
    { 0u, 0u, 0u, 4u }, { 0u, 4u, 4u, 2u }, { 0u, 5u, 5u, 2u }, { 0u, 6u, 6u, 2u },
    { 1u, 1u, 1u, 4u }, { 1u, 3u, 3u, 2u }, { 1u, 5u, 5u, 2u }, { 1u, 7u, 7u, 2u },
    { 2u, 2u, 2u, 4u }, { 2u, 3u, 3u, 2u }, { 2u, 4u, 4u, 2u }, { 2u, 8u, 8u, 2u },
    { 3u, 3u, 1u, 4u }, { 3u, 3u, 2u, 4u }, { 3u, 4u, 5u, 2u }, { 3u, 5u, 4u, 2u },
    { 3u, 7u, 8u, 2u }, { 3u, 8u, 7u, 2u },
    { 4u, 4u, 0u, 4u }, { 4u, 4u, 2u, 4u }, { 4u, 5u, 3u, 2u }, { 4u, 6u, 8u, 2u },
    { 4u, 8u, 6u, 2u },
    { 5u, 5u, 0u, 4u }, { 5u, 5u, 1u, 4u }, { 5u, 6u, 7u, 2u }, { 5u, 7u, 6u, 2u },
    { 6u, 6u, 9u, 4u }, { 7u, 7u, 9u, 4u }, { 8u, 8u, 9u, 4u }
};

/*
_trical_normalisation_product
y = N theta, where N is the Taubin normalisation matrix N_T for the
measurements whose mean quadric basis is `xi` -- plus, if `hyper` is
non-zero, the second-order ("hyper") correction xi e^T + e xi^T, with
e = (1, 1, 1, 0, ..., 0).
*/
/* @implements REQ-FIT-001, REQ-FIT-006 */
void _trical_normalisation_product(const trical_wide_t xi[10],
const trical_wide_t theta[10], int hyper, trical_wide_t y[10]) {
    unsigned int i;
    unsigned int k;

    assert((xi != NULL) && (theta != NULL) && (y != NULL));

    for (i = 0u; i < 10u; i++) {
        y[i] = (trical_wide_t)0.0;
    }
    for (k = 0u; k < 30u; k++) {
        const unsigned int row = TRICAL_N_TERMS[k][0];
        const unsigned int column = TRICAL_N_TERMS[k][1];
        const trical_wide_t value = (trical_wide_t)TRICAL_N_TERMS[k][3] *
                                    xi[TRICAL_N_TERMS[k][2]];

        y[row] += value * theta[column];
        if (row != column) {
            y[column] += value * theta[row];
        }
    }

    if (hyper != 0) {
        const trical_wide_t e_theta = theta[0] + theta[1] + theta[2];
        const trical_wide_t xi_theta = _dot10(xi, theta);

        for (i = 0u; i < 10u; i++) {
            y[i] += xi[i] * e_theta;
        }
        for (i = 0u; i < 3u; i++) {
            y[i] += xi_theta;
        }
    }
}

/* Scales `quadric` to unit Euclidean norm. */
/* @implements REQ-FIT-007, REQ-FIT-008 */
static void _quadric_normalise(trical_wide_t quadric[10]) {
    const trical_wide_t norm2 = _dot10(quadric, quadric);
    unsigned int i;

    if (norm2 > (trical_wide_t)0.0) {
        const trical_wide_t inv = trical_rsqrt(norm2);

        for (i = 0u; i < 10u; i++) {
            quadric[i] *= inv;
        }
    }
}

/*
_trical_quadric_from_calibration
Writes to `quadric` the unit-norm coefficients of the ellipsoid
|A (x - c)| = 1, where `ata` is A^T A:
    F(x) = (x - c)' G (x - c) - 1, i.e. q = -G c, q0 = c' G c - 1
*/
/* @implements REQ-FIT-007, REQ-FIT-008 */
void _trical_quadric_from_calibration(const trical_wide_t ata[9],
const trical_wide_t centre[3], trical_wide_t quadric[10]) {
    trical_wide_t gc[3];
    unsigned int i;

    assert((ata != NULL) && (centre != NULL) && (quadric != NULL));

    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        gc[i] = (ata[row] * centre[0]) + (ata[row + 1u] * centre[1]) +
                (ata[row + 2u] * centre[2]);
    }

    quadric[0] = ata[0];
    quadric[1] = ata[4];
    quadric[2] = ata[8];
    quadric[3] = ata[5];
    quadric[4] = ata[2];
    quadric[5] = ata[1];
    quadric[6] = -gc[0];
    quadric[7] = -gc[1];
    quadric[8] = -gc[2];
    quadric[9] = (centre[0] * gc[0]) + (centre[1] * gc[1]) +
                 (centre[2] * gc[2]) - (trical_wide_t)1.0;

    _quadric_normalise(quadric);
}

/*
_trical_quadric_to_calibration
Finds the centre c and symmetric positive definite A such that the zero set
of `quadric` is |A (x - c)| = 1:
    c = -G^-1 q,  A = (G / rho)^(1/2)  with rho = q' G^-1 q - q0

Returns 0 on success, or -1 if `quadric` is not an ellipsoid of acceptable
shape and size. `a_inverse` may be NULL.
*/
/* @implements REQ-FIT-007, REQ-FIT-009 */
int _trical_quadric_to_calibration(const trical_wide_t quadric[10],
trical_wide_t centre[3], trical_wide_t a[9], trical_wide_t a_inverse[9]) {
    const trical_wide_t ratio_max = (trical_wide_t)TRICAL_AXIS_RATIO_MAX;
    const trical_wide_t ratio2 = ratio_max * ratio_max;
    trical_wide_t g[9];
    trical_wide_t q[3];
    trical_wide_t q0;
    trical_wide_t w[3];
    trical_wide_t v[9];
    trical_wide_t d[3];
    trical_wide_t vtq[3];
    trical_wide_t rho;
    trical_wide_t wmin;
    trical_wide_t wmax;
    trical_wide_t sign = (trical_wide_t)1.0;
    unsigned int i;
    int rc = -1;

    assert((quadric != NULL) && (centre != NULL) && (a != NULL));

    /* a quadric is only defined up to scale; make the trace of G positive */
    if ((quadric[0] + quadric[1] + quadric[2]) < (trical_wide_t)0.0) {
        sign = -(trical_wide_t)1.0;
    }
    g[0] = sign * quadric[0];
    g[4] = sign * quadric[1];
    g[8] = sign * quadric[2];
    g[5] = sign * quadric[3];
    g[7] = g[5];
    g[2] = sign * quadric[4];
    g[6] = g[2];
    g[1] = sign * quadric[5];
    g[3] = g[1];
    q[0] = sign * quadric[6];
    q[1] = sign * quadric[7];
    q[2] = sign * quadric[8];
    q0 = sign * quadric[9];

    trical_eigen_sym3(g, w, v);

    wmin = (w[0] < w[1]) ? ((w[0] < w[2]) ? w[0] : w[2]) :
                           ((w[1] < w[2]) ? w[1] : w[2]);
    wmax = (w[0] > w[1]) ? ((w[0] > w[2]) ? w[0] : w[2]) :
                           ((w[1] > w[2]) ? w[1] : w[2]);

    /* an ellipsoid needs G positive definite; reject extreme shapes too */
    if ((wmin > (trical_wide_t)0.0) && (wmax <= (ratio2 * wmin))) {
        /* c = -G^-1 q and rho = q' G^-1 q - q0, via the eigenvectors of G */
        rho = -q0;
        for (i = 0u; i < 3u; i++) {
            vtq[i] = (v[i] * q[0]) + (v[3u + i] * q[1]) + (v[6u + i] * q[2]);
            rho += (vtq[i] * vtq[i]) / w[i];
        }
        if ((rho > (trical_wide_t)0.0) && (_wide_isfinite(rho) != 0)) {
            int ok = 1;

            for (i = 0u; i < 3u; i++) {
                const unsigned int row = i * 3u;

                centre[i] = -(((v[row] * vtq[0]) / w[0]) +
                              ((v[row + 1u] * vtq[1]) / w[1]) +
                              ((v[row + 2u] * vtq[2]) / w[2]));
                if (_wide_isfinite(centre[i]) == 0) {
                    ok = 0;
                    break;
                }
            }

            if (ok != 0) {
                /*
                The principal scale factors, which are the reciprocals of the
                semi-axes. The normalised coordinates are scaled so that these
                are about 1 for the initial estimate; a fit that is wildly
                different (e.g. a nearly flat "ellipsoid" through a small patch
                of measurements, or a tiny one around a few of them) is not
                credible.
                */
                for (i = 0u; i < 3u; i++) {
                    d[i] = trical_sqrt(w[i] / rho);
                    if ((_wide_isfinite(d[i]) == 0) ||
                            !((d[i] * (trical_wide_t)TRICAL_SIZE_MAX) >
                              (trical_wide_t)1.0) ||
                            !((d[i] * (trical_wide_t)TRICAL_SIZE_MIN) <
                              (trical_wide_t)1.0)) {
                        ok = 0;
                        break;
                    }
                }
            }

            if (ok != 0) {
                _similarity3(v, d, a);

                if (a_inverse != NULL) {
                    for (i = 0u; i < 3u; i++) {
                        d[i] = (trical_wide_t)1.0 / d[i];
                    }
                    _similarity3(v, d, a_inverse);
                }

                rc = 0;
            }
        }
    }

    return rc;
}

/*
_trical_quadric_translate
Re-expresses `quadric` in coordinates x' = x - delta, and normalises it:
    F = (x' + delta)' G (x' + delta) + 2 q' (x' + delta) + q0
so G is unchanged, q' = q + G delta, q0' = q0 + 2 q' delta + delta' G delta.
*/
/* @implements REQ-FIT-007, REQ-FIT-008 */
void _trical_quadric_translate(trical_wide_t quadric[10],
const trical_wide_t delta[3]) {
    trical_wide_t gd[3];

    assert((quadric != NULL) && (delta != NULL));

    gd[0] = (quadric[0] * delta[0]) + (quadric[5] * delta[1]) +
            (quadric[4] * delta[2]);
    gd[1] = (quadric[5] * delta[0]) + (quadric[1] * delta[1]) +
            (quadric[3] * delta[2]);
    gd[2] = (quadric[4] * delta[0]) + (quadric[3] * delta[1]) +
            (quadric[2] * delta[2]);

    quadric[9] += ((trical_wide_t)2.0 *
                   ((quadric[6] * delta[0]) + (quadric[7] * delta[1]) +
                    (quadric[8] * delta[2]))) +
                  (delta[0] * gd[0]) + (delta[1] * gd[1]) +
                  (delta[2] * gd[2]);
    quadric[6] += gd[0];
    quadric[7] += gd[1];
    quadric[8] += gd[2];

    _quadric_normalise(quadric);
}

/*
_trical_polar_rotation
Writes to `q` the rotation matrix closest to `k`: the solution of Wahba's
problem for the attitude profile matrix `k`.

With the singular value decomposition k = U S V' that is U diag(1, 1, d) V',
where d = det(U) det(V). The directions for the two largest singular values
are found here from the eigenvectors of k' k, and the third as their cross
product, on both sides. So the result is a proper rotation to within
rounding however small the third singular value is: reference directions
that all lie in one plane determine the rotation perfectly well.

Returns 0 on success, or -1 if `k` has (numerically) fewer than two
independent directions.
*/
/* @implements REQ-FIT-007, REQ-FIT-010 */
int _trical_polar_rotation(const trical_wide_t k[9], trical_wide_t q[9]) {
    trical_wide_t ktk[9];
    trical_wide_t w[3];
    trical_wide_t v[9];
    trical_wide_t u1[3];
    trical_wide_t u2[3];
    trical_wide_t u3[3];
    trical_wide_t v1[3];
    trical_wide_t v2[3];
    trical_wide_t v3[3];
    trical_wide_t norm1;
    trical_wide_t norm2;
    trical_wide_t dot;
    unsigned int i;
    unsigned int j;
    unsigned int first = 0u;
    unsigned int second;
    int rc = -1;

    assert((k != NULL) && (q != NULL));

    for (i = 0u; i < 3u; i++) {
        for (j = 0u; j < 3u; j++) {
            ktk[(i * 3u) + j] = (k[i] * k[j]) +
                                (k[3u + i] * k[3u + j]) +
                                (k[6u + i] * k[6u + j]);
        }
    }

    trical_eigen_sym3(ktk, w, v);

    /* the two largest squared singular values */
    for (i = 1u; i < 3u; i++) {
        if (w[i] > w[first]) {
            first = i;
        }
    }
    second = (first + 1u) % 3u;
    if (w[(first + 2u) % 3u] > w[second]) {
        second = (first + 2u) % 3u;
    }

    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        v1[i] = v[row + first];
        v2[i] = v[row + second];
    }
    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        u1[i] = (k[row] * v1[0]) + (k[row + 1u] * v1[1]) +
                (k[row + 2u] * v1[2]);
        u2[i] = (k[row] * v2[0]) + (k[row + 1u] * v2[1]) +
                (k[row + 2u] * v2[2]);
    }

    norm1 = trical_sqrt((u1[0] * u1[0]) + (u1[1] * u1[1]) + (u1[2] * u1[2]));
    if ((norm1 > (trical_wide_t)0.0) && (_wide_isfinite(norm1) != 0)) {
        for (i = 0u; i < 3u; i++) {
            u1[i] /= norm1;
        }

        /* k v2 is orthogonal to k v1 already, but for rounding */
        dot = (u1[0] * u2[0]) + (u1[1] * u2[1]) + (u1[2] * u2[2]);
        for (i = 0u; i < 3u; i++) {
            u2[i] -= dot * u1[i];
        }
        norm2 = trical_sqrt((u2[0] * u2[0]) + (u2[1] * u2[1]) +
                            (u2[2] * u2[2]));
        if ((norm2 > (norm1 * TRICAL_WIDE_EPSILON * (trical_wide_t)64.0)) &&
                (_wide_isfinite(norm2) != 0)) {
            for (i = 0u; i < 3u; i++) {
                u2[i] /= norm2;
            }

            u3[0] = (u1[1] * u2[2]) - (u1[2] * u2[1]);
            u3[1] = (u1[2] * u2[0]) - (u1[0] * u2[2]);
            u3[2] = (u1[0] * u2[1]) - (u1[1] * u2[0]);
            v3[0] = (v1[1] * v2[2]) - (v1[2] * v2[1]);
            v3[1] = (v1[2] * v2[0]) - (v1[0] * v2[2]);
            v3[2] = (v1[0] * v2[1]) - (v1[1] * v2[0]);

            for (i = 0u; i < 3u; i++) {
                const unsigned int row = i * 3u;

                for (j = 0u; j < 3u; j++) {
                    q[row + j] = (u1[i] * v1[j]) + (u2[i] * v2[j]) +
                                 (u3[i] * v3[j]);
                }
            }

            rc = 0;
        }
    }

    return rc;
}

/*
_trical_recentre
Moves the origin of the normalised coordinates by (approximately) `shift`,
re-expressing everything that is stored in those coordinates.
*/
/* @implements REQ-FIT-011, REQ-FIT-013 */
void _trical_recentre(TRICAL_instance_t *instance,
const trical_wide_t shift[3]) {
    trical_wide_t delta[3];
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 3u; i++) {
        /*
        The origin is stored in single precision, so apply exactly the shift
        that the rounded origin represents.
        */
        const float origin = (float)((trical_wide_t)instance->priv.origin[i] +
            ((trical_wide_t)instance->priv.scale * shift[i]));

        delta[i] = ((trical_wide_t)origin -
                    (trical_wide_t)instance->priv.origin[i]) /
                   (trical_wide_t)instance->priv.scale;
        instance->priv.origin[i] = origin;
    }

    _trical_moments_shift(instance->priv.moments, delta);

    /* sum f (x - delta)' = sum f x' - (sum f) delta' */
    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        for (j = 0u; j < 3u; j++) {
            instance->priv.cross[row + j] -=
                instance->priv.cross[9u + i] * delta[j];
        }
    }

    _trical_quadric_translate(instance->priv.quadric, delta);
    _trical_quadric_translate(instance->priv.quadric_prior, delta);

    for (i = 0u; i < 3u; i++) {
        instance->priv.data_mean[i] -= (float)delta[i];
    }
}

/*
Measurement noise standard deviation assumed by the fit, in normalised units
(i.e. as a fraction of the size of the ellipsoid): the estimate from the data
once there is one; until then the user's value, within limits.
*/
/* @implements REQ-FIT-012 */
static trical_wide_t _noise_assumed(const TRICAL_instance_t *instance) {
    const trical_wide_t lower = (trical_wide_t)TRICAL_NOISE_INITIAL_MIN;
    const trical_wide_t upper = (trical_wide_t)TRICAL_NOISE_INITIAL_MAX;
    trical_wide_t result;

    if (instance->priv.noise_estimate > 0.0f) {
        result = (trical_wide_t)instance->priv.noise_estimate;
    } else {
        const trical_wide_t noise = (trical_wide_t)instance->measurement_noise /
                                    (trical_wide_t)instance->priv.scale;

        /* written so that a NaN ends up at the lower limit */
        result = (noise > upper) ? upper : ((noise > lower) ? noise : lower);
    }

    return result;
}

/*
Sets the size of the cells that measurements are grouped into (in the units
of the measurements): TRICAL_GATE times the size of the ellipsoid, or
TRICAL_GATE_NOISE times the noise if that is more, so that noise alone does
not carry the measurements of a sensor at rest from one cell to the next.
The number of measurements used per cell is in proportion to its size, so
that a moving sensor contributes the same number per distance moved.
*/
/* @implements REQ-FIT-012 */
static void _gate_update(TRICAL_instance_t *instance) {
    const trical_wide_t noise = (trical_wide_t)TRICAL_GATE_NOISE *
                                _noise_assumed(instance);
    const trical_wide_t gate = (noise > (trical_wide_t)TRICAL_GATE) ? noise :
                               (trical_wide_t)TRICAL_GATE;
    const trical_wide_t quota = ((trical_wide_t)TRICAL_CELL_QUOTA * gate) /
                                (trical_wide_t)TRICAL_GATE;

    instance->priv.gate = (float)gate * instance->priv.scale;
    instance->priv.cell_quota =
        (unsigned short)((quota < (trical_wide_t)60000.0) ?
                         quota : (trical_wide_t)60000.0);
}

/*
_trical_start
Starts accumulating, taking the current `state` of `instance` as the initial
estimate -- except that the initial bias is `bias`, if that is not NULL.
`state` itself is not changed. Returns 0 on success, or -1 (leaving
`instance` untouched) if `state` is not a usable calibration.
*/
/* @implements REQ-FIT-011, REQ-FIT-012 */
int _trical_start(TRICAL_instance_t *instance, const float bias[3]) {
    const trical_wide_t ratio_max = (trical_wide_t)TRICAL_AXIS_RATIO_MAX;
    const trical_wide_t ratio2 = ratio_max * ratio_max;
    trical_wide_t a[9];
    trical_wide_t ata[9];
    trical_wide_t w[3];
    trical_wide_t v[9];
    trical_wide_t d[3];
    trical_wide_t s[9];
    trical_wide_t rotation[9];
    trical_wide_t centre[3] = {
        (trical_wide_t)0.0, (trical_wide_t)0.0, (trical_wide_t)0.0
    };
    trical_wide_t wmin;
    trical_wide_t wmax;
    trical_wide_t mean_scale = (trical_wide_t)0.0;
    float origin[3];
    unsigned int i;
    unsigned int j;
    int ok = 1;
    int rc = -1;

    assert(instance != NULL);

    /* (I + D) from the state; reject anything that is not finite */
    for (i = 0u; i < 3u; i++) {
        const unsigned int row = i * 3u;

        origin[i] = (bias != NULL) ? bias[i] : instance->state[i];
        if (_wide_isfinite((trical_wide_t)origin[i]) == 0) {
            ok = 0;
        } else {
            for (j = 0u; j < 3u; j++) {
                const trical_wide_t diag =
                    (i == j) ? (trical_wide_t)1.0 : (trical_wide_t)0.0;

                a[row + j] =
                    (trical_wide_t)instance->state[3u + row + j] + diag;
                if (_wide_isfinite(a[row + j]) == 0) {
                    ok = 0;
                    break;
                }
            }
        }
        if (ok == 0) {
            break;
        }
    }

    if ((ok != 0) && (_float_isfinite(instance->field_norm) != 0) &&
            (instance->field_norm >= TRICAL_NORM_MIN) &&
            (instance->field_norm <= TRICAL_NORM_MAX)) {
        /* (I + D)' (I + D) defines the ellipsoid; it must be a sane one */
        for (i = 0u; i < 3u; i++) {
            const unsigned int row = i * 3u;

            for (j = 0u; j < 3u; j++) {
                ata[row + j] = (a[i] * a[j]) +
                               (a[3u + i] * a[3u + j]) +
                               (a[6u + i] * a[6u + j]);
            }
        }
        trical_eigen_sym3(ata, w, v);

        wmin = (w[0] < w[1]) ? ((w[0] < w[2]) ? w[0] : w[2]) :
                               ((w[1] < w[2]) ? w[1] : w[2]);
        wmax = (w[0] > w[1]) ? ((w[0] > w[2]) ? w[0] : w[2]) :
                               ((w[1] > w[2]) ? w[1] : w[2]);
#if TRICAL_WIDE_IS_FLOAT
        if ((wmin > (trical_wide_t)0.0) && (wmax <= (ratio2 * wmin)) &&
                (_wide_isfinite(wmax) != 0)) {
#else
        /* Finite float inputs satisfy |ata| <= 3 * FLT_MAX^2 << DBL_MAX. */
        if ((wmin > (trical_wide_t)0.0) && (wmax <= (ratio2 * wmin))) {
#endif
            /* rotation part: (I + D) [(I + D)' (I + D)]^(-1/2) */
            for (i = 0u; i < 3u; i++) {
                const trical_wide_t inv = trical_rsqrt(w[i]);

                d[i] = inv;
                mean_scale += (w[i] * inv) / (trical_wide_t)3.0;
            }
            _similarity3(v, d, s);
            _mul33(a, s, rotation);

            /*
            If that is the identity to within rounding (as it is for any
            symmetric initial estimate), make it exactly so: the scale estimate
            is then exactly symmetric until reference directions say otherwise.
            */
            wmax = (trical_wide_t)0.0;
            for (i = 0u; i < 9u; i++) {
                const trical_wide_t ident =
                    ((i % 4u) == 0u) ? (trical_wide_t)1.0 : (trical_wide_t)0.0;
                const trical_wide_t difference = trical_abs(rotation[i] - ident);

                if (difference > wmax) {
                    wmax = difference;
                }
            }
            if (wmax < (trical_wide_t)1e-5) {
                for (i = 0u; i < 9u; i++) {
                    rotation[i] = ((i % 4u) == 0u) ?
                        (trical_wide_t)1.0 : (trical_wide_t)0.0;
                }
            }

            /*
            The size of the ellipsoid in the units of the measurements, which
            is the unit of the normalised coordinates, has to be such that
            squares of distances between measurements are representable.
            */
            wmin = (trical_wide_t)instance->field_norm / mean_scale;
            if ((wmin >= (trical_wide_t)TRICAL_SCALE_MIN) &&
                    (wmin <= (trical_wide_t)TRICAL_SCALE_MAX)) {
                /* all checks passed: commit */
                (void)memset(&instance->priv, 0, sizeof(instance->priv));

                for (i = 0u; i < 9u; i++) {
                    instance->priv.rotation_prior[i] = (float)rotation[i];
                }
                (void)memcpy(instance->priv.origin, origin,
                             sizeof(instance->priv.origin));
                instance->priv.data_range2 = TRICAL_RANGE * TRICAL_RANGE;

                /*
                Normalised coordinates: x = (measurement - origin) / scale,
                with the origin at the initial bias and the scale such that
                the initial ellipsoid |(I + D) scale x| = field norm has a
                mean radius of about 1.
                */
                instance->priv.scale = (float)wmin;
                for (i = 0u; i < 9u; i++) {
                    ata[i] /= mean_scale * mean_scale;
                }
                _trical_quadric_from_calibration(ata, centre,
                                                 instance->priv.quadric_prior);
                (void)memcpy(instance->priv.quadric,
                             instance->priv.quadric_prior,
                             sizeof(instance->priv.quadric));

                (void)memcpy(instance->priv.published, instance->state,
                             sizeof(instance->priv.published));
                instance->priv.started = 1u;
                _gate_update(instance);

                rc = 0;
            }
        }
    }

    return rc;
}

/*
Centre c = -G^-1 q, squared size rho = q' G^-1 q - q0 and trace of G of the
ellipsoid `theta`, with the sign of theta taken such that the trace is
positive. Returns 0 on success, or -1 if `theta` is not an ellipsoid.
*/
/* @implements REQ-FIT-009 */
static int _ellipsoid(const trical_wide_t theta[10], trical_wide_t centre[3],
trical_wide_t *rho, trical_wide_t *trace) {
    trical_wide_t g[9];
    trical_wide_t q[3];
    trical_wide_t sign = (trical_wide_t)1.0;
    unsigned int i;
    int rc = -1;

    *trace = theta[0] + theta[1] + theta[2];
    if (*trace < (trical_wide_t)0.0) {
        sign = -(trical_wide_t)1.0;
        *trace = -*trace;
    }

    /* lower triangle of G */
    g[0] = sign * theta[0];
    g[3] = sign * theta[5];
    g[4] = sign * theta[1];
    g[6] = sign * theta[4];
    g[7] = sign * theta[3];
    g[8] = sign * theta[2];
    if (trical_cholesky(g, 3u) == 0) {
        for (i = 0u; i < 3u; i++) {
            q[i] = sign * theta[6u + i];
            centre[i] = -q[i];
        }
        trical_cholesky_solve(g, 3u, centre);

        *rho = -((q[0] * centre[0]) + (q[1] * centre[1]) + (q[2] * centre[2])) -
               (sign * theta[9]);
        if ((*rho > (trical_wide_t)0.0) && (_wide_isfinite(*rho) != 0)) {
            rc = 0;
        }
    }

    return rc;
}

/*
The prior, which holds the fit to the initial estimate where the
measurements do not determine it. It is a quadratic penalty theta' Q theta,
with Q the sum of three positive semi-definite terms:

- shape (rank 5): the part of G that is not proportional to the G of the
  prior quadric, i.e. differences in the ratios and directions of the
  principal scale factors;
- size (rank 1): (tr G - k rho)^2 / 3, where k is tr G / rho of the prior
  quadric, i.e. a difference in the overall scale factor. rho is not linear
  in theta, so -F(c) is used instead, with c the centre of the current
  solution, which agrees with it to second order in the distance of c from
  the centre of the solution;
- bias (rank 3): |G c0 + q|^2 = |G (c0 - c)|^2, where c0 is the centre of
  the prior quadric and c that of the solution.

With G = t (I + 2 dA) for small differences dA in the scale factors, these
are 4 t^2 |dA|^2 (Frobenius) and t^2 |c - c0|^2; and the squared distance of
a measurement from the ellipsoid, d^2, contributes 4 t^2 d^2 to
theta' M theta. So with a weight of w the prior is worth w (|dA|^2 +
|c - c0|^2 / 4) of mean squared distance, whatever the coordinates.

The first two terms are what makes sense of measurements that cover only
part of the ellipsoid: the scale factors are seldom far from their initial
values. The bias can be, by several times the size of the ellipsoid, and a
quadratic penalty on that would then swamp everything. So the bias term is
weighted down by 1 / (1 + d^2 / TRICAL_PRIOR_BIAS_RANGE^2), where d is the
RMS distance of the measurements from the prior ellipsoid: the evidence
that the initial estimate is wrong. (That depends only on the measurements,
not on the current solution, so noise cannot wear the hold on the bias down
by pushing the solution about.)

The shape and size terms can be strengthened by a factor, which in the limit
gives the fit of an ellipsoid of the initial shape and size wherever the
measurements put it -- which is always an acceptable ellipsoid.
*/
typedef struct {
    /* shape: the unit vector, in the Frobenius metric, of the prior G */
    trical_wide_t shape[6];
    /* size and (weighted) bias terms, as row vectors */
    trical_wide_t size[10];
    trical_wide_t bias[3][10];
    /* factors by which the shape and size terms are strengthened */
    trical_wide_t shape_boost;
    trical_wide_t size_boost;
    /* tr G / rho of the prior quadric */
    trical_wide_t kappa;
    /*
    how well the prior quadric itself fits the measurements: 1 if as well
    as the current solution does, falling to 0 as it is found wanting
    */
    trical_wide_t hold;
} _prior_t;

/* weights of the elements of theta in the Frobenius norm of G */
static const unsigned char TRICAL_G_METRIC[6] = { 1u, 1u, 1u, 2u, 2u, 2u };

/*
Sets the size term of `prior` for a solution whose centre is (near) `c`:
(tr G + kappa F(c)) / sqrt(3), with F(c) = xi(c) . theta.
*/
/* @implements REQ-FIT-014 */
static void _prior_size(_prior_t *prior, const trical_wide_t c[3]) {
    const trical_wide_t root = trical_sqrt((trical_wide_t)3.0);
    const trical_wide_t kappa = prior->kappa;
    const trical_wide_t two_kappa = (trical_wide_t)2.0 * kappa;

    prior->size[0] = ((kappa * c[0] * c[0]) + (trical_wide_t)1.0) / root;
    prior->size[1] = ((kappa * c[1] * c[1]) + (trical_wide_t)1.0) / root;
    prior->size[2] = ((kappa * c[2] * c[2]) + (trical_wide_t)1.0) / root;
    prior->size[3] = (two_kappa * c[1] * c[2]) / root;
    prior->size[4] = (two_kappa * c[0] * c[2]) / root;
    prior->size[5] = (two_kappa * c[0] * c[1]) / root;
    prior->size[6] = (two_kappa * c[0]) / root;
    prior->size[7] = (two_kappa * c[1]) / root;
    prior->size[8] = (two_kappa * c[2]) / root;
    prior->size[9] = kappa / root;
}

/*
Sets up the prior of `instance` about its current solution, given the mean
quadric basis `xi` of the measurements. Returns 0 on success, or -1 if the
prior or current quadric is not an ellipsoid (which cannot happen unless
something is corrupt).
*/
/* @implements REQ-FIT-014 */
static int _prior_init(const TRICAL_instance_t *instance,
const trical_wide_t xi[10], _prior_t *prior, trical_wide_t centre[3]) {
    const trical_wide_t *theta0 = instance->priv.quadric_prior;
    const trical_wide_t bias_range = (trical_wide_t)TRICAL_PRIOR_BIAS_RANGE;
    const trical_wide_t range2 = bias_range * bias_range;
    const trical_wide_t count = instance->priv.moments[0];
    trical_wide_t c0[3];
    trical_wide_t c[3];
    trical_wide_t rho0;
    trical_wide_t rho;
    trical_wide_t trace0;
    trical_wide_t trace;
    trical_wide_t norm = (trical_wide_t)0.0;
    trical_wide_t mt[10];
    trical_wide_t nt[10];
    trical_wide_t fit;
    trical_wide_t gradient2;
    trical_wide_t kappa;
    trical_wide_t beta;
    unsigned int i;
    int rc = -1;

    if ((_ellipsoid(theta0, c0, &rho0, &trace0) == 0) &&
            (_ellipsoid(instance->priv.quadric, c, &rho, &trace) == 0)) {
        (void)memcpy(centre, c, sizeof(c));
        prior->shape_boost = (trical_wide_t)1.0;
        prior->size_boost = (trical_wide_t)1.0;

        for (i = 0u; i < 6u; i++) {
            norm += (trical_wide_t)TRICAL_G_METRIC[i] * theta0[i] * theta0[i];
        }
        norm = trical_sqrt(norm);
        for (i = 0u; i < 6u; i++) {
            prior->shape[i] = theta0[i] / norm;
        }

        kappa = trace0 / rho0;
        prior->kappa = kappa;
        _prior_size(prior, c);

        /*
        The evidence that the initial bias is wrong sets the weight of the bias
        term: the mean squared distance of the measurements from the prior
        ellipsoid (Taubin's approximation, which reads low far from the
        ellipsoid); or the square of the distance by which the mean of the
        measurements lies outside it, if that is more (no measurement can be
        further from the bias than the size of the ellipsoid, 3 / kappa being
        its mean squared semi-axis). Written so that a NaN, or measurements
        where Taubin's approximation breaks down (at the centre of the
        ellipsoid), give no weight.
        */
        _trical_moment_product(instance->priv.moments, theta0, mt);
        _trical_normalisation_product(xi, theta0, 0, nt);
        fit = _dot10(theta0, mt);
        gradient2 = _dot10(theta0, nt);

        /* rounding can leave a perfect fit slightly negative */
        if (fit < (trical_wide_t)0.0) {
            fit = (trical_wide_t)0.0;
        }

        beta = (trical_wide_t)0.0;
        prior->hold = (trical_wide_t)0.0;
        if ((gradient2 > (trical_wide_t)0.0) && (fit >= (trical_wide_t)0.0)) {
            trical_wide_t evidence2 = fit / gradient2;
            trical_wide_t excess = (trical_wide_t)0.0;

            for (i = 0u; i < 3u; i++) {
                const trical_wide_t mean = (xi[6u + i] / (trical_wide_t)2.0) -
                                           c0[i];

                excess += mean * mean;
            }
            excess = trical_sqrt(excess) -
                     trical_sqrt((trical_wide_t)3.0 / kappa);
            if ((excess > (trical_wide_t)0.0) &&
                    ((excess * excess) > evidence2)) {
                evidence2 = excess * excess;
            }

            beta = range2 / (range2 + evidence2);
            beta = (beta >= (trical_wide_t)0.0) ?
                   trical_sqrt(beta) : (trical_wide_t)0.0;

            /*
            Is there, on the other hand, any evidence against the initial
            estimate at all? Not if the prior ellipsoid fits the measurements
            as well as the current solution does, which has had nine parameters
            adjusted to them: then whatever separates the two is something
            that the measurements do not determine, and the prior should hold
            it firmly (see _regularisation).
            */
            if (count > (trical_wide_t)9.0) {
                const trical_wide_t limit =
                    (trical_wide_t)TRICAL_PRIOR_HOLD_EXCESS;
                trical_wide_t best;
                trical_wide_t floor2;

                /*
                The mean squared distance of the measurements from an ellipsoid
                cannot be told from zero below the noise floor, or below the
                rounding errors of the sums.
                */
                floor2 = (trical_wide_t)TRICAL_PRIOR_HOLD_ROUNDING *
                         trical_sqrt(count) * TRICAL_WIDE_EPSILON;
#if !TRICAL_WIDE_IS_FLOAT || !TRICAL_NOISE_FLOOR_IS_DEFAULT || \
    !TRICAL_HOLD_ROUND_IS_DEFAULT
                /*
                In single precision with default tuning and count > 9,
                64 * sqrt(count) * FLT_EPSILON exceeds TRICAL_NOISE_FLOOR^2
                (1e-8) unconditionally; retain the clamp for double precision
                and for any custom TRICAL_NOISE_FLOOR or
                TRICAL_PRIOR_HOLD_ROUNDING override.
                */
                {
                    const trical_wide_t nf = (trical_wide_t)TRICAL_NOISE_FLOOR;
                    const trical_wide_t nf2 = nf * nf;

                    if (floor2 < nf2) {
                        floor2 = nf2;
                    }
                }
#endif

                _trical_moment_product(instance->priv.moments,
                                       instance->priv.quadric, mt);
                _trical_normalisation_product(xi, instance->priv.quadric, 0,
                                              nt);
                fit = _dot10(instance->priv.quadric, mt);
                gradient2 = _dot10(instance->priv.quadric, nt);

                if (gradient2 > (trical_wide_t)0.0) {
                    const trical_wide_t ratio =
                        (fit > (trical_wide_t)0.0) ?
                        (fit / gradient2) : (trical_wide_t)0.0;

                    best = (ratio * count) / (count - (trical_wide_t)9.0);
                    if (!(best > floor2)) {
                        best = floor2;
                    }

                    excess = (evidence2 / best) - (trical_wide_t)1.0;
                    if (excess > (trical_wide_t)0.0) {
                        excess /= limit;
                        prior->hold = (trical_wide_t)1.0 /
                                      ((trical_wide_t)1.0 + (excess * excess));
                    } else if (excess <= (trical_wide_t)0.0) {
                        prior->hold = (trical_wide_t)1.0;
                    } else {
                        /* excess is NaN; leave prior->hold at 0 */
                    }
                }
            }
        }

        /* sqrt(beta) (G c0 + q) */
        (void)memset(prior->bias, 0, sizeof(prior->bias));
        prior->bias[0][0] = beta * c0[0];
        prior->bias[0][5] = beta * c0[1];
        prior->bias[0][4] = beta * c0[2];
        prior->bias[0][6] = beta;
        prior->bias[1][5] = beta * c0[0];
        prior->bias[1][1] = beta * c0[1];
        prior->bias[1][3] = beta * c0[2];
        prior->bias[1][7] = beta;
        prior->bias[2][4] = beta * c0[0];
        prior->bias[2][3] = beta * c0[1];
        prior->bias[2][2] = beta * c0[2];
        prior->bias[2][8] = beta;

        rc = 0;
    }

    return rc;
}

/* y = Q theta for the prior matrix Q */
/* @implements REQ-FIT-014 */
static void _prior_product(const _prior_t *prior,
const trical_wide_t theta[10], trical_wide_t y[10]) {
    trical_wide_t projection = (trical_wide_t)0.0;
    const trical_wide_t size = _dot10(prior->size, theta);
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 6u; i++) {
        projection += (trical_wide_t)TRICAL_G_METRIC[i] * prior->shape[i] *
                      theta[i];
    }
    for (i = 0u; i < 10u; i++) {
        y[i] = prior->size_boost * size * prior->size[i];
        if (i < 6u) {
            y[i] += prior->shape_boost * (trical_wide_t)TRICAL_G_METRIC[i] *
                    (theta[i] - (projection * prior->shape[i]));
        }
    }
    for (j = 0u; j < 3u; j++) {
        const trical_wide_t bias = _dot10(prior->bias[j], theta);

        for (i = 0u; i < 10u; i++) {
            y[i] += bias * prior->bias[j][i];
        }
    }
}

/* Element (i, j) of the prior matrix Q */
/* @implements REQ-FIT-014 */
static trical_wide_t _prior_element(const _prior_t *prior, unsigned int i,
unsigned int j) {
    trical_wide_t value = (prior->size_boost * prior->size[i] * prior->size[j]) +
                          (prior->bias[0][i] * prior->bias[0][j]) +
                          (prior->bias[1][i] * prior->bias[1][j]) +
                          (prior->bias[2][i] * prior->bias[2][j]);

    assert(j <= i);
    if (i < 6u) {
        trical_wide_t shape = -(trical_wide_t)TRICAL_G_METRIC[i] *
            (trical_wide_t)TRICAL_G_METRIC[j] * prior->shape[i] *
            prior->shape[j];

        if (i == j) {
            shape += (trical_wide_t)TRICAL_G_METRIC[i];
        }
        value += prior->shape_boost * shape;
    }

    return value;
}

/*
The Rayleigh quotient theta' M theta / theta' N theta: an estimate of the
variance of the measurement noise, if theta fits the measurements as well as
an ellipsoid can. Zero if it is not positive.
*/
/* @implements REQ-FIT-015 */
static trical_wide_t _quotient(const trical_wide_t *sums,
const trical_wide_t xi[10], const trical_wide_t theta[10]) {
    trical_wide_t mt[10];
    trical_wide_t nt[10];
    trical_wide_t fit;
    trical_wide_t norm;

    _trical_moment_product(sums, theta, mt);
    _trical_normalisation_product(xi, theta, 1, nt);
    fit = _dot10(theta, mt);
    norm = _dot10(theta, nt);

    return ((fit > (trical_wide_t)0.0) && (norm > (trical_wide_t)0.0)) ?
           (fit / norm) : (trical_wide_t)0.0;
}

/*
Works out, from the current solution, the two numbers that define the next
eigenproblem (see _trical_refit): the noise correction `lambda` and the
weight of the prior.
*/
/* @implements REQ-FIT-015 */
static void _regularisation(const TRICAL_instance_t *instance,
const trical_wide_t xi[10], const _prior_t *prior, trical_wide_t *lambda,
trical_wide_t *weight) {
    const trical_wide_t *theta = instance->priv.quadric;
    const trical_wide_t count = instance->priv.moments[0];
    const trical_wide_t noise = _noise_assumed(instance);
    trical_wide_t limit;

    /*
    lambda: the Rayleigh quotient of the current solution, which converges
    on the smallest eigenvalue of M theta = lambda N theta. It is an estimate
    of the noise variance, so it is limited to what that could credibly be:
    until there are enough measurements to tell, a few times what the noise
    is assumed to be (the first few measurements may be nowhere near the
    initial estimate, and that is not noise); after that, a tenth of the
    size of the ellipsoid -- correcting for more would not rescue a fit that
    poor. Written so that a NaN ends up at the limit.
    */
    limit = (trical_wide_t)TRICAL_CORRECTION_MAX;
    if ((count < (trical_wide_t)TRICAL_NOISE_MIN_COUNT) &&
            (((trical_wide_t)4.0 * noise * noise) < limit)) {
        limit = (trical_wide_t)4.0 * noise * noise;
    }

    *lambda = _quotient(instance->priv.moments, xi, theta);
    if (!(*lambda < limit)) {
        *lambda = limit;
    }

    /*
    The weight of the prior, in units of squared distance:
        noise^2 (TRICAL_PRIOR_BASE + g sqrt(count)) / count
    The first term is a prior standard deviation of about a tenth in the
    scale factors, and a tenth of the field norm in the bias, for
    TRICAL_PRIOR_BASE = 300.

    The second is there because noise does not leave alone what the
    measurements do not determine: the fit of an ellipsoid to noisy
    measurements can always be improved a little, by chance, by moving it
    in such a direction, and the improvement on offer grows as sqrt(count).
    The prior has to outweigh that, or the estimate wanders -- by about
    4 / g, as a fraction of the field norm. So g is TRICAL_PRIOR_GROWTH,
    which is as much as an initial estimate that the measurements contradict
    can be allowed without getting in their way, plus TRICAL_PRIOR_HOLD to
    the extent that they do not contradict it.
    */
    *weight = (noise * noise *
        ((trical_wide_t)TRICAL_PRIOR_BASE +
         (((trical_wide_t)TRICAL_PRIOR_GROWTH +
           ((trical_wide_t)TRICAL_PRIOR_HOLD * prior->hold)) *
          trical_sqrt(count)))) / count;

    /*
    ...but never less than the rounding errors of the sums amount to: with
    a margin, to the extent that the initial estimate is worth holding on
    to.
    */
    limit = ((trical_wide_t)1.0 +
             (((trical_wide_t)TRICAL_PRIOR_ROUNDING - (trical_wide_t)1.0) *
              prior->hold)) *
            trical_sqrt(count) * TRICAL_WIDE_EPSILON;
    if (*weight < limit) {
        *weight = limit;
    }
}

/*
Writes to `c` the Cholesky factor of
    M - lambda N + weight Q + shift I
where M and N are the moment and (hyper) normalisation matrices of the
measurements and Q is the prior matrix, where the shift makes the matrix
safely positive definite: `shift` to begin with, and ten times more at each
further attempt, up to TRICAL_SHIFT_MAX; the shift that worked is left in
`shift`. Each factorisation attempted takes one from `budget`. Returns 0 on
success, or -1 if no reasonable shift does or the budget runs out.
*/
/* @implements REQ-FIT-015 */
static int _factorise(const trical_wide_t *sums, const trical_wide_t xi[10],
const _prior_t *prior, trical_wide_t lambda, trical_wide_t weight,
trical_wide_t c[100], trical_wide_t *shift, unsigned int *budget) {
    const trical_wide_t scale = (trical_wide_t)1.0 / sums[0];
    unsigned int i;
    unsigned int j;
    unsigned int k;
    int rc = -1;

    if (!(*shift > TRICAL_SHIFT)) {
        *shift = TRICAL_SHIFT;
    }

    for (; (*shift < (trical_wide_t)TRICAL_SHIFT_MAX) && (*budget > 0u);
            *shift *= (trical_wide_t)10.0) {
        *budget -= 1u;

        /* only the lower triangle is needed */
        for (i = 0u; i < 10u; i++) {
            for (j = 0u; j <= i; j++) {
                c[(i * 10u) + j] =
                    (((trical_wide_t)TRICAL_XI_COEF[i] *
                      (trical_wide_t)TRICAL_XI_COEF[j]) *
                     sums[TRICAL_M_INDEX[i][j]] * scale) +
                    (weight * _prior_element(prior, i, j));
            }
            c[(i * 10u) + i] += *shift;
        }

        /* - lambda N_T (its terms are of the upper triangle) */
        for (k = 0u; k < 30u; k++) {
            c[((unsigned int)TRICAL_N_TERMS[k][1] * 10u) +
              (unsigned int)TRICAL_N_TERMS[k][0]] -=
                lambda * (trical_wide_t)TRICAL_N_TERMS[k][3] *
                xi[TRICAL_N_TERMS[k][2]];
        }
        /* - lambda (xi e' + e xi') */
        for (j = 0u; j < 3u; j++) {
            for (i = j; i < 10u; i++) {
                c[(i * 10u) + j] -=
                    lambda * (xi[i] + ((i < 3u) ? xi[j] : (trical_wide_t)0.0));
            }
        }

        if (trical_cholesky(c, 10u) == 0) {
            rc = 0;
            break;
        }
    }

    return rc;
}

/*
Finds the eigenvector for the smallest eigenvalue of the matrix whose
(shifted) Cholesky factor is `c`, by inverse iteration from `theta`. Returns
the squared change in theta over the last iteration, or -1 if the iteration
broke down.
*/
/* @implements REQ-FIT-015 */
static trical_wide_t _smallest_eigenvector(const trical_wide_t c[100],
trical_wide_t theta[10]) {
    /* squared change in theta at which the iteration has converged */
#if TRICAL_WIDE_IS_FLOAT
    const trical_wide_t tolerance = (trical_wide_t)1e-8;
#else
    const trical_wide_t tolerance = (trical_wide_t)1e-14;
#endif
    trical_wide_t y[10];
    trical_wide_t change = (trical_wide_t)0.0;
    unsigned int i;
    unsigned int iteration;

    for (iteration = 0u; iteration < TRICAL_ITERATIONS_MAX; iteration++) {
        trical_wide_t inv;
        int stop = 0;

        (void)memcpy(y, theta, sizeof(y));
        trical_cholesky_solve(c, 10u, y);

        /* theta' C^-1 theta > 0, so the sign of theta is preserved */
        inv = trical_rsqrt(_dot10(y, y));
        if ((!(inv > (trical_wide_t)0.0)) || (_wide_isfinite(inv) == 0)) {
            change = -(trical_wide_t)1.0;
            stop = 1;
        } else {
            change = (trical_wide_t)0.0;
            for (i = 0u; i < 10u; i++) {
                const trical_wide_t next = y[i] * inv;

                change += (next - theta[i]) * (next - theta[i]);
                theta[i] = next;
            }

            if (((iteration + 1u) >= TRICAL_ITERATIONS_MIN) &&
                    (change < tolerance)) {
                stop = 1;
            }
        }
        if (stop != 0) {
            break;
        }
    }

    return change;
}

/*
Writes the calibration (centre, a) of the normalised ellipsoid to the state
of `instance`, including the rotation derived from the reference directions
-- but leaving the bias as it is if `keep_bias` is non-zero. Returns 0 if it
did, or -1 if the result cannot be represented (which takes an absurd field
norm), in which case the state is left as it was.
*/
/* @implements REQ-FIT-017 */
static int _publish(TRICAL_instance_t *instance,
const trical_wide_t centre[3], const trical_wide_t a[9], int keep_bias) {
    const trical_wide_t gain = (trical_wide_t)instance->field_norm /
                               (trical_wide_t)instance->priv.scale;
    trical_wide_t rotation[9];
    trical_wide_t k[9];
    trical_wide_t full[9];
    float next[TRICAL_STATE_DIM];
    unsigned int i;
    unsigned int j;
    int aligned = -1;
    int ok = 1;
    int rc = -1;

    if (instance->priv.reference_count > 0u) {
        /*
        Attitude profile matrix K = E[f c'], where c = a (x - centre) is the
        calibrated reading scaled to unit length:
            sum f c' = (sum f x' - (sum f) centre') a
        A small multiple of the prior rotation settles whatever the data
        leave undetermined.
        */
        const trical_wide_t *cross = instance->priv.cross;
        const trical_wide_t scale = (trical_wide_t)1.0 /
            (trical_wide_t)instance->priv.reference_count;
        trical_wide_t fx[9];

        for (i = 0u; i < 3u; i++) {
            for (j = 0u; j < 3u; j++) {
                fx[(i * 3u) + j] = (cross[(i * 3u) + j] -
                                    (cross[9u + i] * centre[j])) * scale;
            }
        }
        _mul33(fx, a, k);
        for (i = 0u; i < 9u; i++) {
            k[i] += (trical_wide_t)TRICAL_ROTATION_PRIOR *
                    (trical_wide_t)instance->priv.rotation_prior[i];
        }

        aligned = _trical_polar_rotation(k, rotation);
    }
    if (aligned != 0) {
        for (i = 0u; i < 9u; i++) {
            rotation[i] = (trical_wide_t)instance->priv.rotation_prior[i];
        }
    }

    _mul33(rotation, a, full);

    /* whatever else happens, nothing that is not a number gets out */
    for (i = 0u; i < 3u; i++) {
        trical_wide_t value = (trical_wide_t)instance->priv.origin[i] +
                              ((trical_wide_t)instance->priv.scale * centre[i]);

        if (_wide_isfloat(value) == 0) {
            ok = 0;
        } else {
            next[i] = (keep_bias != 0) ? instance->state[i] : (float)value;

            for (j = 0u; j < 3u; j++) {
                const trical_wide_t diag =
                    (i == j) ? (trical_wide_t)1.0 : (trical_wide_t)0.0;

                value = (gain * full[(i * 3u) + j]) - diag;
                if (_wide_isfloat(value) == 0) {
                    ok = 0;
                    break;
                }
                next[3u + (i * 3u) + j] = (float)value;
            }
        }
        if (ok == 0) {
            break;
        }
    }

    if (ok != 0) {
        (void)memcpy(instance->state, next, sizeof(instance->state));
        (void)memcpy(instance->priv.published, next,
                     sizeof(instance->priv.published));
        rc = 0;
    }

    return rc;
}

/*
One step of the fit: finds the unit vector theta that makes

    theta' (M - lambda N + w Q) theta

smallest, where w Q is the prior about the current solution of `instance`
(see _prior_t), and lambda is `correction`, or the Rayleigh quotient
theta' M theta / theta' N theta of the current solution if `correction` is
negative (in either case subject to the limits in _regularisation). That is
an ordinary symmetric eigenproblem, solved by inverse iteration from the
current solution.

`budget` is the number of matrix factorisations (the bulk of the work) that
may still be made for this refit; the step fails rather than exceed it. That
bounds the time a refit can take, whatever the data.

The size term of the prior presumes that the centre of the result is near
that of the current solution. If it turns out not to be, the term is set up
again about the new centre and the problem solved again, a few times if
need be. If the result is not an ellipsoid at all, the centre of the best
fit of an ellipsoid of the initial shape (which is a much better-posed
problem) is tried instead.

If the result is still not an acceptable ellipsoid, the step falls back on
the one without the noise correction, which is biased but as stable as can
be; and if that will not do either, the hold on the scale factors is
strengthened step by step, which leads to an ellipsoid of the initial shape
and size fitted to the measurements by its position alone.

Returns 0 on success, with the solution in `theta` and as (`centre`, `a`),
the Cholesky factor of the matrix in `c`, the correction that was used in
`lambda`, and the squared change in theta over the last iteration in
`change`; or -1 on failure.
*/
/* @implements REQ-FIT-016 */
static int _fit_step(const TRICAL_instance_t *instance,
const trical_wide_t xi[10], trical_wide_t correction, _prior_t *prior,
trical_wide_t c[100],
trical_wide_t theta[10], trical_wide_t centre[3], trical_wide_t a[9],
trical_wide_t *lambda, trical_wide_t *weight, trical_wide_t *change,
trical_wide_t *shift, unsigned int *budget) {
    const trical_wide_t limit2 = (trical_wide_t)TRICAL_PRIOR_RECENTRE *
                                 (trical_wide_t)TRICAL_PRIOR_RECENTRE;
    const trical_wide_t *sums = instance->priv.moments;
    trical_wide_t base[3];
    trical_wide_t about[3];
    trical_wide_t found[3];
    trical_wide_t rho;
    trical_wide_t trace;
    trical_wide_t probe_shift = (trical_wide_t)0.0;
    unsigned int i;
    unsigned int attempt = 0u;
    unsigned int recentred = 0u;
    int probed = 0;
    int done = 0;
    int rc = -1;

    if (_prior_init(instance, xi, prior, base) == 0) {
        (void)memcpy(about, base, sizeof(about));
        _regularisation(instance, xi, prior, lambda, weight);
        if (correction >= (trical_wide_t)0.0) {
            assert(correction < *lambda);
            *lambda = correction;
        }

        while ((done == 0) && (*budget > 0u)) {
            int ellipsoid = 0;

            *change = -(trical_wide_t)1.0;
            if (_factorise(sums, xi, prior, *lambda, *weight, c, shift,
                           budget) == 0) {
                (void)memcpy(theta, instance->priv.quadric,
                             10u * sizeof(theta[0]));
                *change = _smallest_eigenvector(c, theta);
            }
            if (*change >= (trical_wide_t)0.0) {
                if (_ellipsoid(theta, found, &rho, &trace) == 0) {
                    ellipsoid = 1;
                }
            }

            if ((ellipsoid == 0) && (probed == 0)) {
                /*
                Where would an ellipsoid of the initial shape, of any size, be?
                (Strengthening the hold on the shape to the exclusion of
                everything else gives that.)
                */
                const trical_wide_t shape = prior->shape_boost;
                const trical_wide_t size = prior->size_boost;

                probed = 1;
                prior->shape_boost = (trical_wide_t)TRICAL_FIT_PROBE / *weight;
                prior->size_boost = (trical_wide_t)0.0;
                if (_factorise(sums, xi, prior, (trical_wide_t)0.0, *weight, c,
                               &probe_shift, budget) == 0) {
                    (void)memcpy(theta, instance->priv.quadric,
                                 10u * sizeof(theta[0]));

                    /*
                    Only an ellipsoid of a plausible size says anything about
                    where the centre is: measurements that are all in one
                    place, for instance, are best fitted by one that has shrunk
                    to nothing around them.
                    */
                    if ((_smallest_eigenvector(c, theta) >=
                         (trical_wide_t)0.0) &&
                            (_trical_quadric_to_calibration(theta, found, a,
                                                            NULL) == 0)) {
                        ellipsoid = 1;
                    }
                }
                prior->shape_boost = shape;
                prior->size_boost = size;

                if (ellipsoid != 0) {
                    (void)memcpy(base, found, sizeof(base));
                    (void)memcpy(about, base, sizeof(about));
                    _prior_size(prior, about);
                    continue;
                }
            }

            /* is the size term set up about the right place? */
            if ((ellipsoid != 0) &&
                    (recentred < TRICAL_PRIOR_RECENTRE_LIMIT)) {
                trical_wide_t distance2 = (trical_wide_t)0.0;

                for (i = 0u; i < 3u; i++) {
                    distance2 += (found[i] - about[i]) * (found[i] - about[i]);
                }
                if (!(distance2 < limit2)) {
                    (void)memcpy(about, found, sizeof(about));
                    _prior_size(prior, about);
                    recentred++;
                    continue;
                }
            }

            if ((ellipsoid != 0) &&
                    (_trical_quadric_to_calibration(theta, centre, a,
                                                    NULL) == 0)) {
                rc = 0;
                done = 1;
            } else if (attempt >= TRICAL_FIT_ATTEMPTS) {
                done = 1;
            } else {
                attempt++;
                if (*lambda > (trical_wide_t)0.0) {
                    /* without the correction the matrix is positive semi-definite */
                    *lambda = (trical_wide_t)0.0;
                    *shift = (trical_wide_t)0.0;
                } else {
                    prior->shape_boost *= (trical_wide_t)TRICAL_FIT_PRIOR_STEP;
                    prior->size_boost *= (trical_wide_t)TRICAL_FIT_PRIOR_STEP;
                }

                /* start again from where the size term was first set up */
                (void)memcpy(about, base, sizeof(about));
                _prior_size(prior, about);
            }
        }
    }

    return rc;
}

/*
_trical_republish
Writes to `state` the calibration that the current solution of `instance`
amounts to with its current field norm. Returns 0 on success, or -1 (and
`state` is untouched) if that is not a set of finite numbers.
*/
/* @implements REQ-FIT-017 */
int _trical_republish(TRICAL_instance_t *instance) {
    trical_wide_t centre[3];
    trical_wide_t a[9];
    int rc = -1;

    assert(instance != NULL);

    if ((instance->priv.started != 0u) &&
            (_trical_quadric_to_calibration(instance->priv.quadric, centre, a,
                                            NULL) == 0)) {
        int keep_bias = 0;

        /*
        Until there has been a fit, the solution is the initial estimate, whose
        bias is the one in `state` -- or, after a restart, a first guess that
        is not worth publishing: `state` keeps the bias it has.
        */
        if (memcmp(instance->priv.quadric, instance->priv.quadric_prior,
                   sizeof(instance->priv.quadric)) == 0) {
            keep_bias = 1;
        }
        rc = _publish(instance, centre, a, keep_bias);
    }

    return rc;
}

/*
_trical_refit
Refits the calibration to the measurements accumulated so far, and updates
`state` if a valid fit is obtained.

Each refit is one step of the "renormalisation" iteration of [1] (see
_fit_step), which converges on the solution of M theta = lambda N theta as
fits succeed one another. That relies on the previous solution being a fair
approximation to the next one. Where it evidently is not -- the fit comes
out much closer to the measurements than the noise it was corrected for --
the step is repeated with the correction that the fit itself implies.
*/
/* @implements REQ-FIT-011, REQ-FIT-017 */
void _trical_refit(TRICAL_instance_t *instance) {
    trical_wide_t c[100];
    trical_wide_t xi[10];
    trical_wide_t theta[10];
    trical_wide_t centre[3];
    trical_wide_t a[9];
    trical_wide_t count;
    trical_wide_t overlap;
    trical_wide_t lambda;
    trical_wide_t weight;
    trical_wide_t change;
    trical_wide_t shift;
    _prior_t prior;
    unsigned int i;
    unsigned int budget = TRICAL_FIT_BUDGET;

    assert(instance != NULL);

    count = instance->priv.moments[0];
    if ((instance->priv.started != 0u) && (count > (trical_wide_t)0.0)) {
        int fit_ok = 0;

        /*
        Sums in single precision cannot grow for ever: beyond a certain number
        of measurements, adding one more is lost in rounding. Halving the sums
        (and with them the weight of everything so far) before that happens
        costs nothing but a very long memory.
        */
        /* @implements REQ-FIT-017, CON-004 */
#if TRICAL_COUNT_MAX > 0
        if (count >= (trical_wide_t)TRICAL_COUNT_MAX) {
            for (i = 0u; i < (unsigned int)TRICAL_NUM_MOMENTS; i++) {
                instance->priv.moments[i] /= (trical_wide_t)2.0;
            }
            for (i = 0u; i < 12u; i++) {
                instance->priv.cross[i] /= (trical_wide_t)2.0;
            }
            instance->priv.reference_count -=
                instance->priv.reference_count / 2u;
            count = instance->priv.moments[0];
        }
#endif

        /* @implements REQ-FIT-013, REQ-FIT-017 */
        /*
        Keep the origin of the normalised coordinates near the data, which keeps
        the problem well conditioned.
        */
        {
            trical_wide_t mean[3];
            trical_wide_t distance2 = (trical_wide_t)0.0;

            for (i = 0u; i < 3u; i++) {
                mean[i] = instance->priv.moments[1u + i] / count;
                distance2 += mean[i] * mean[i];
            }
            if (distance2 > ((trical_wide_t)TRICAL_RECENTRE *
                             (trical_wide_t)TRICAL_RECENTRE)) {
                _trical_recentre(instance, mean);
            }
        }

        _trical_basis_mean(instance->priv.moments, xi);

        /*
        Refresh the range of measurements accepted as plausible: within a few
        times the RMS radius of the data from their mean (xi holds the mean
        squares of the coordinates, and twice their means).
        */
        if (count >= (trical_wide_t)TRICAL_OUTLIER_MIN_COUNT) {
            trical_wide_t radius2 = xi[0] + xi[1] + xi[2];
            float range;

            for (i = 0u; i < 3u; i++) {
                const trical_wide_t mean = xi[6u + i] / (trical_wide_t)2.0;

                radius2 -= mean * mean;
                instance->priv.data_mean[i] = (float)mean;
            }
            range = TRICAL_OUTLIER_RANGE *
                    (1.0f + (float)trical_sqrt(
                        (radius2 > (trical_wide_t)0.0) ?
                        radius2 : (trical_wide_t)0.0));
            instance->priv.data_range2 = range * range;
        }

        /* @implements REQ-FIT-016, REQ-FIT-017 */
        /* begin a little below the shift that the last fit needed */
        shift = (trical_wide_t)instance->priv.shift / (trical_wide_t)10.0;

        if (_fit_step(instance, xi, -(trical_wide_t)1.0, &prior, c, theta,
                      centre, a, &lambda, &weight, &change, &shift,
                      &budget) == 0) {
            fit_ok = 1;
            if (lambda > (trical_wide_t)0.0) {
                const trical_wide_t quotient = _quotient(instance->priv.moments,
                                                         xi, theta);

                if (quotient <
                        ((trical_wide_t)TRICAL_CORRECTION_REPEAT * lambda)) {
                    if (_fit_step(instance, xi, quotient, &prior, c, theta,
                                  centre, a, &lambda, &weight, &change, &shift,
                                  &budget) != 0) {
                        fit_ok = 0;
                    }
                }
            }
        }

        if (fit_ok != 0) {
            instance->priv.shift = (float)shift;

            overlap = trical_abs(_dot10(theta, instance->priv.quadric));
            (void)memcpy(instance->priv.quadric, theta, sizeof(theta));

            /*
            Estimate the measurement noise from the fit: the Taubin quotient
            theta' M theta / theta' N_T theta is the mean squared distance of the
            measurements from the ellipsoid.

            If the fit is being held away from the data by the prior, or has not
            settled yet, that distance includes misfit as well as noise, so it is an
            upper bound. Lowering the assumed noise to it is therefore always safe.
            Raising the assumed noise is only done when the fit has settled and
            would not be much better with a much weaker prior -- otherwise a poor
            fit would be mistaken for noise, which would strengthen the prior, which
            would keep the fit poor.
            */
            /* @implements REQ-FIT-017 */
            if (count >= (trical_wide_t)TRICAL_NOISE_MIN_COUNT) {
                trical_wide_t mt[10];
                trical_wide_t nt[10];
                trical_wide_t fit;
                trical_wide_t norm_t;
                trical_wide_t estimate = -(trical_wide_t)1.0;

                _trical_moment_product(instance->priv.moments, theta, mt);
                _trical_normalisation_product(xi, theta, 0, nt);
                fit = _dot10(theta, mt);
                norm_t = _dot10(theta, nt);

                /* rounding can leave a perfect fit slightly negative */
                if (!(fit > (trical_wide_t)0.0)) {
                    fit = (trical_wide_t)0.0;
                }

                if (norm_t > (trical_wide_t)0.0) {
                    /* nine parameters were fitted */
                    estimate = trical_sqrt(((fit / norm_t) * count) /
                                           (count - (trical_wide_t)9.0));
                    if (!(estimate > (trical_wide_t)TRICAL_NOISE_FLOOR)) {
                        estimate = (trical_wide_t)TRICAL_NOISE_FLOOR;
                    }
                    if (!(estimate < (trical_wide_t)TRICAL_NOISE_MAX)) {
                        estimate = (trical_wide_t)TRICAL_NOISE_MAX;
                    }
                }

                if ((estimate > (trical_wide_t)0.0) &&
                        (estimate < _noise_assumed(instance))) {
                    instance->priv.noise_estimate = (float)estimate;
                } else if ((estimate > ((trical_wide_t)TRICAL_NOISE_RAISE *
                                        _noise_assumed(instance))) &&
                        (change < (trical_wide_t)1e-8) &&
                        (overlap > ((trical_wide_t)1.0 -
                                    (trical_wide_t)1e-5))) {
                    /*
                    The pull of the prior on theta is the gradient of its penalty,
                    less the part along theta: g = w (Q theta - (theta' Q theta)
                    theta). Were the prior weakened by a factor e, the fit would to
                    first order move by (1 - e) C_e^-1 g, where C_e is the matrix
                    with the weakened prior, and the quantity minimised would fall
                    by (1 - e)^2 g' C_e^-1 g. (The factorisation in `c` is finished
                    with, so C_e can go there.)
                    */
                    const trical_wide_t weaker =
                        (trical_wide_t)TRICAL_NOISE_WEAKER;
                    trical_wide_t g[10];
                    trical_wide_t y[10];
                    trical_wide_t penalty;

                    _prior_product(&prior, theta, g);
                    penalty = _dot10(theta, g);
                    for (i = 0u; i < 10u; i++) {
                        g[i] = weight * (g[i] - (penalty * theta[i]));
                        y[i] = g[i];
                    }

                    if (_factorise(instance->priv.moments, xi, &prior, lambda,
                                   weaker * weight, c, &shift, &budget) == 0) {
                        trical_cholesky_solve(c, 10u, y);

                        if ((((trical_wide_t)1.0 - weaker) *
                             ((trical_wide_t)1.0 - weaker) *
                             _dot10(g, y)) <
                                ((trical_wide_t)TRICAL_NOISE_MISFIT * fit)) {
                            instance->priv.noise_estimate = (float)estimate;
                        }
                    }
                } else {
                    /* keep current noise estimate */
                }
            }

            _gate_update(instance);

            /*
            From now on measurements can be judged by the estimate: the magnitude
            of a calibrated measurement should be within a few times the noise of
            the field norm -- or within a fixed fraction of it, if that is more,
            since the estimate may still be poor where there have been few
            measurements.
            */
            if ((_publish(instance, centre, a, 0) == 0) &&
                    (count >= (trical_wide_t)TRICAL_OUTLIER_MIN_COUNT)) {
                const trical_wide_t noise =
                    (trical_wide_t)TRICAL_OUTLIER_NOISE *
                    _noise_assumed(instance);

                instance->priv.fit_gate =
                    (noise > (trical_wide_t)TRICAL_OUTLIER_FIT) ?
                    (float)noise : TRICAL_OUTLIER_FIT;
            }
        }
    }
}

/*
_trical_variance
Writes approximate variances of the elements of `state` to `variance`.

To first order the covariance of the unit quadric vector theta is
    (s^2 theta' N_T theta / count) (M - lambda N)^+
(cf. [1], eq. 67, with the weights replaced by their mean), where ^+ is the
inverse on the complement of theta. This is propagated to the state through
a numerical Jacobian of the quadric-to-calibration conversion.
*/
/* @implements REQ-FIT-018 */
void _trical_variance(const TRICAL_instance_t *instance,
float variance[TRICAL_STATE_DIM]) {
#if TRICAL_WIDE_IS_FLOAT
    const trical_wide_t step = (trical_wide_t)3e-3;
#else
    const trical_wide_t step = (trical_wide_t)1e-4;
#endif
    trical_wide_t c[100];
    trical_wide_t xi[10];
    trical_wide_t u[10];
    trical_wide_t y[10];
    trical_wide_t full[9];
    trical_wide_t base_inverse[9];
    trical_wide_t centre[3];
    trical_wide_t a[9];
    trical_wide_t current[9];
    float jac[TRICAL_STATE_DIM][10];
    const trical_wide_t *theta;
    trical_wide_t count;
    trical_wide_t norm_t;
    trical_wide_t noise;
    trical_wide_t factor;
    trical_wide_t lambda;
    trical_wide_t weight;
    trical_wide_t shift;
    _prior_t prior;
    unsigned int i;
    unsigned int j;
    unsigned int k;
    unsigned int side;
    unsigned int budget = TRICAL_FIT_BUDGET;

    assert((instance != NULL) && (variance != NULL));

    /* @implements REQ-FIT-019 */
    /*
    Until there is something better, the nominal prior: a tenth of the size
    of the ellipsoid in the bias, and a tenth in the scale factors, in the
    units that the current scale estimate implies (its mean squared
    singular value being the conversion).
    */
    {
        float units2 = 0.0f;
        float bias;
        float scale = 1e-2f;

        for (i = 0u; i < 9u; i++) {
            const float diag = ((i % 4u) == 0u) ? 1.0f : 0.0f;
            const float element = instance->state[3u + i] + diag;

            units2 += (element * element) / 3.0f;
        }
        bias = 1e-2f * instance->field_norm * instance->field_norm;
        if ((units2 > 0.0f) && (_float_isfinite(units2) != 0) &&
                (_float_isfinite(bias / units2) != 0)) {
            bias /= units2;
            scale *= units2;
        }
        if (_float_isfinite(bias) == 0) {
            bias = 1e-2f;
        }

        for (i = 0u; i < 3u; i++) {
            variance[i] = bias;
        }
        for (i = 3u; i < (unsigned int)TRICAL_STATE_DIM; i++) {
            variance[i] = scale;
        }
    }

    count = instance->priv.moments[0];
    if ((instance->priv.started != 0u) && (count >= (trical_wide_t)1.0) &&
            (memcmp(instance->state, instance->priv.published,
                    sizeof(instance->state)) == 0)) {
        /* @implements REQ-FIT-020 */
        theta = instance->priv.quadric;
        _trical_basis_mean(instance->priv.moments, xi);
        shift = (trical_wide_t)instance->priv.shift;
        if (_prior_init(instance, xi, &prior, centre) == 0) {
            _regularisation(instance, xi, &prior, &lambda, &weight);
            if ((_factorise(instance->priv.moments, xi, &prior, lambda, weight,
                            c, &shift, &budget) == 0) &&
                    (_trical_quadric_to_calibration(theta, centre, a,
                                                    base_inverse) == 0)) {
                _trical_normalisation_product(xi, theta, 0, y);
                norm_t = _dot10(theta, y);
                noise = _noise_assumed(instance);
                factor = (noise * noise * norm_t) / count;
                if ((factor > (trical_wide_t)0.0) &&
                        (_wide_isfinite(factor) != 0)) {
                    int jac_ok = 1;

                    /*
                    The state is (origin + scale centre, R A - I) with
                    A = gain a and R the rotation, held fixed:
                    R A = (I + D) a0^-1 a, where a0 is the current a.
                    */
                    for (i = 0u; i < 3u; i++) {
                        for (j = 0u; j < 3u; j++) {
                            const trical_wide_t diag =
                                (i == j) ?
                                (trical_wide_t)1.0 : (trical_wide_t)0.0;

                            current[(i * 3u) + j] =
                                (trical_wide_t)instance->state[
                                    3u + (i * 3u) + j] + diag;
                        }
                    }
                    _mul33(current, base_inverse, full);

                    /* numerical Jacobian of the state with respect to theta */
                    for (k = 0u; k < 10u; k++) {
                        trical_wide_t value[2][TRICAL_STATE_DIM];

                        for (side = 0u; side < 2u; side++) {
                            trical_wide_t perturbed[10];
                            trical_wide_t product[9];

                            (void)memcpy(perturbed, theta, sizeof(perturbed));
                            perturbed[k] += (side != 0u) ? -step : step;

                            if (_trical_quadric_to_calibration(
                                    perturbed, centre, a, NULL) != 0) {
                                jac_ok = 0;
                                break;
                            }
                            _mul33(full, a, product);

                            for (i = 0u; i < 3u; i++) {
                                value[side][i] =
                                    (trical_wide_t)instance->priv.scale *
                                    centre[i];
                            }
                            for (i = 0u; i < 9u; i++) {
                                value[side][3u + i] = product[i];
                            }
                        }

                        if (jac_ok != 0) {
                            for (i = 0u; i < (unsigned int)TRICAL_STATE_DIM;
                                    i++) {
                                const trical_wide_t slope =
                                    (value[0][i] - value[1][i]) /
                                    ((trical_wide_t)2.0 * step);

                                if (_wide_isfloat(slope) == 0) {
                                    jac_ok = 0;
                                    break;
                                }
                                jac[i][k] = (float)slope;
                            }
                        }

                        if (jac_ok == 0) {
                            break;
                        }
                    }

                    if (jac_ok != 0) {
                        /*
                        variance[i] = factor * jac[i] V jac[i]', with
                        V = P C^-1 P and P = I - theta theta' (which projects
                        theta out)
                        */
                        for (i = 0u; i < (unsigned int)TRICAL_STATE_DIM; i++) {
                            trical_wide_t along = (trical_wide_t)0.0;
                            trical_wide_t result;

                            for (k = 0u; k < 10u; k++) {
                                along += (trical_wide_t)jac[i][k] * theta[k];
                            }
                            for (k = 0u; k < 10u; k++) {
                                u[k] = (trical_wide_t)jac[i][k] -
                                       (along * theta[k]);
                                y[k] = u[k];
                            }
                            trical_cholesky_solve(c, 10u, y);

                            /* P y . u, and u is already orthogonal to theta */
                            result = factor * _dot10(u, y);

                            /* written so that a NaN leaves the default in place */
                            if (result >= (trical_wide_t)0.0) {
                                variance[i] =
                                    (_wide_isfloat(result) != 0) ?
                                    (float)result : FLT_MAX;
                            }
                        }
                    }
                }
            }
        }
    }
}
