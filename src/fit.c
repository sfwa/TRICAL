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
static const trical_wide_t TRICAL_XI_COEF[10] = {
    (trical_wide_t)1.0, (trical_wide_t)1.0, (trical_wide_t)1.0,
    (trical_wide_t)2.0, (trical_wide_t)2.0, (trical_wide_t)2.0,
    (trical_wide_t)2.0, (trical_wide_t)2.0, (trical_wide_t)2.0,
    (trical_wide_t)1.0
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

/* a . b */
/* @implements REQ-FIT-002 */
static trical_wide_t _dot3(const trical_wide_t a[3],
const trical_wide_t b[3]) {
    return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

/* c = a x b */
/* @implements REQ-FIT-002 */
static void _cross3(const trical_wide_t a[3], const trical_wide_t b[3],
trical_wide_t c[3]) {
    c[0] = (a[1] * b[2]) - (a[2] * b[1]);
    c[1] = (a[2] * b[0]) - (a[0] * b[2]);
    c[2] = (a[0] * b[1]) - (a[1] * b[0]);
}

/* out = a' a, for 3x3 matrices */
/* @implements REQ-FIT-002 */
static void _gram33(const trical_wide_t a[9], trical_wide_t out[9]) {
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 3u; i++) {
        for (j = 0u; j < 3u; j++) {
            out[(i * 3u) + j] = (a[i] * a[j]) + (a[3u + i] * a[3u + j]) +
                                (a[6u + i] * a[6u + j]);
        }
    }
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
Converts sums of monomials of x to sums of monomials of (x - delta), one axis
at a time. Since (x - d)^a = (x - d)^(a - 1) x - d (x - d)^(a - 1), subtracting
d times the sum for x^(a - 1) from that for x^a, for each a from the highest
down, raises the power of (x - d) in every one of them by one -- as far as that
goes; so four passes make them all powers of (x - d).

The monomials are in order of their degree n = a + b + c, then of t = b + c,
then of c, and there are (n + 1) (n + 2) / 2 of degree n. So with one factor of
x less, a monomial is n (n + 1) / 2 places further up; with one of y less, t
more than that; and with one of z less, t + 1 more.
*/
/* @implements REQ-FIT-001, REQ-FIT-004 */
void _trical_moments_shift(trical_wide_t sums[TRICAL_NUM_MOMENTS],
const trical_wide_t delta[3]) {
    unsigned int axis;
    unsigned int pass;

    assert((sums != NULL) && (delta != NULL));

    for (axis = 0u; axis < 3u; axis++) {
        for (pass = 1u; pass <= 4u; pass++) {
            unsigned int place = (unsigned int)TRICAL_NUM_MOMENTS;
            unsigned int n;

            for (n = 4u; n >= pass; n--) {
                unsigned int t = n + 1u;

                while (t > 0u) {
                    unsigned int c = t;

                    t--;
                    while (c > 0u) {
                        unsigned int exponents[3];

                        c--;
                        place--;
                        exponents[0] = n - t;
                        exponents[1] = t - c;
                        exponents[2] = c;
                        if (exponents[axis] >= pass) {
                            const unsigned int back = ((n * (n + 1u)) / 2u) +
                                ((axis == 0u) ? 0u : (t + axis - 1u));

                            sums[place] -= delta[axis] * sums[place - back];
                        }
                    }
                }
            }
        }
    }
}

/* The quadric basis xi at the point `x`. */
/* @implements REQ-FIT-005 */
static void _basis(const trical_wide_t x[3], trical_wide_t xi[10]) {
    const trical_wide_t x2 = x[0] + x[0];
    const trical_wide_t y2 = x[1] + x[1];

    xi[0] = x[0] * x[0];
    xi[1] = x[1] * x[1];
    xi[2] = x[2] * x[2];
    xi[3] = y2 * x[2];
    xi[4] = x2 * x[2];
    xi[5] = x2 * x[1];
    xi[6] = x2;
    xi[7] = y2;
    xi[8] = x[2] + x[2];
    xi[9] = (trical_wide_t)1.0;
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
        xi[i] = TRICAL_XI_COEF[i] *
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
        scaled[j] = TRICAL_XI_COEF[j] * theta[j];
    }
    for (i = 0u; i < 10u; i++) {
        const unsigned char *index = TRICAL_M_INDEX[i];
        trical_wide_t s = (trical_wide_t)0.0;

        for (j = 0u; j < 10u; j++) {
            s += sums[index[j]] * scaled[j];
        }
        y[i] = TRICAL_XI_COEF[i] * s * scale;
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
        out[6u + i] = half * ((a[i] * b[3]) + (a[3] * b[i]));
    }
    out[3] = half * ((a[1] * b[2]) + (a[2] * b[1]));
    out[4] = half * ((a[0] * b[2]) + (a[2] * b[0]));
    out[5] = half * ((a[0] * b[1]) + (a[1] * b[0]));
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
                ((trical_wide_t)state[3u + (3u * i) + j] +
                 ((i == j) ? (trical_wide_t)1 : (trical_wide_t)0));
            affine[(4u * i) + j] = a * (trical_wide_t)instance->priv.scale;
            affine[(4u * i) + 3u] += a *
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
                         (unsigned int)UINT_MAX : (unsigned int)count;
            }
        }
    }
    if (admitted != NULL) {
        *admitted = weight;
    }
    return ok;
}

/*
theta' M theta, where M = E[xi xi'] is the mean moment matrix of the quadric
basis. M is symmetric, so that is the sum over its upper triangle, one row
to a line, with the elements off the diagonal counted twice. It is written
out in full because it is evaluated three times in each refit, and a loop over
TRICAL_M_INDEX takes three to four times as long.
*/
/* @implements REQ-FIT-005 */
static trical_wide_t _moment_form(const trical_wide_t m[TRICAL_NUM_MOMENTS],
const trical_wide_t theta[10]) {
    const trical_wide_t two = (trical_wide_t)2.0;
    /* the coefficients of F(x): theta times those of the basis */
    const trical_wide_t xx = theta[0];
    const trical_wide_t yy = theta[1];
    const trical_wide_t zz = theta[2];
    const trical_wide_t yz = two * theta[3];
    const trical_wide_t xz = two * theta[4];
    const trical_wide_t xy = two * theta[5];
    const trical_wide_t x = two * theta[6];
    const trical_wide_t y = two * theta[7];
    const trical_wide_t z = two * theta[8];
    const trical_wide_t w = theta[9];
    trical_wide_t s;

    s = xx * ((m[20] * xx) + (two * ((m[23] * yy) + (m[25] * zz) +
        (m[24] * yz) + (m[22] * xz) + (m[21] * xy) + (m[10] * x) +
        (m[11] * y) + (m[12] * z) + (m[4] * w))));
    s += yy * ((m[30] * yy) + (two * ((m[32] * zz) + (m[31] * yz) +
         (m[27] * xz) + (m[26] * xy) + (m[13] * x) + (m[16] * y) +
         (m[17] * z) + (m[7] * w))));
    s += zz * ((m[34] * zz) + (two * ((m[33] * yz) + (m[29] * xz) +
         (m[28] * xy) + (m[15] * x) + (m[18] * y) + (m[19] * z) +
         (m[9] * w))));
    s += yz * ((m[32] * yz) + (two * ((m[28] * xz) + (m[27] * xy) +
         (m[14] * x) + (m[17] * y) + (m[18] * z) + (m[8] * w))));
    s += xz * ((m[25] * xz) + (two * ((m[24] * xy) + (m[12] * x) +
         (m[14] * y) + (m[15] * z) + (m[6] * w))));
    s += xy * ((m[23] * xy) + (two * ((m[11] * x) + (m[13] * y) +
         (m[14] * z) + (m[5] * w))));
    s += x * ((m[4] * x) + (two * ((m[5] * y) + (m[6] * z) + (m[1] * w))));
    s += y * ((m[7] * y) + (two * ((m[8] * z) + (m[2] * w))));
    s += z * ((m[9] * z) + (two * (m[3] * w)));
    s += w * (m[0] * w);

    return s / m[0];
}

/*
Element (i, j) of the symmetric 4x4 matrix [G, q; q', q0] of a quadric is
element TRICAL_Q_INDEX[i][j] of theta. The basis xi is laid out in the same
way, so this is also where the first and second moments of x are in its
mean (those off the diagonal being twice the moment).
*/
static const unsigned char TRICAL_Q_INDEX[4][4] = {
    { 0u, 5u, 4u, 6u },
    { 5u, 1u, 3u, 7u },
    { 4u, 3u, 2u, 8u },
    { 6u, 7u, 8u, 9u }
};

/*
_trical_misfit
Evaluates how well the quadric `theta` fits the measurements whose sums are
`sums` and whose mean quadric basis is `xi` (see _trical_misfit_t).
*/
/* @implements REQ-FIT-001, REQ-FIT-005, REQ-FIT-006 */
void _trical_misfit(const trical_wide_t sums[TRICAL_NUM_MOMENTS],
const trical_wide_t xi[10], const trical_wide_t theta[10],
_trical_misfit_t *misfit) {
    trical_wide_t gradient2 = (trical_wide_t)0.0;
    unsigned int i;

    assert((sums != NULL) && (xi != NULL) && (theta != NULL) &&
           (misfit != NULL));

    misfit->fit = _moment_form(sums, theta);

    /* dF/dx = 2 (G x + q), one component at a time */
    for (i = 0u; i < 3u; i++) {
        const unsigned char *index = TRICAL_Q_INDEX[i];
        const trical_wide_t x = theta[index[0]];
        const trical_wide_t y = theta[index[1]];
        const trical_wide_t z = theta[index[2]];
        const trical_wide_t w = theta[index[3]];

        gradient2 += (x * ((xi[0] * x) + (xi[5] * y) + (xi[4] * z) +
                           (xi[6] * w))) +
                     (y * ((xi[1] * y) + (xi[3] * z) + (xi[7] * w))) +
                     (z * ((xi[2] * z) + (xi[8] * w))) + (w * w);
    }
    misfit->gradient2 = (trical_wide_t)4.0 * gradient2;
    misfit->hyper = (trical_wide_t)2.0 * (theta[0] + theta[1] + theta[2]) *
                    _dot10(xi, theta);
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

        gc[i] = _dot3(&ata[row], centre);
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
    quadric[9] = _dot3(centre, gc) - (trical_wide_t)1.0;

    _quadric_normalise(quadric);
}

/*
The centre c of the ellipsoid `theta`, and the factor `gamma` that puts it in
the form gamma F(x) = |A (x - c)|^2 - 1:
    c = -G^-1 q,  gamma = 1 / (q' G^-1 q - q0)
Returns 0 on success, or -1 if `theta` is not an ellipsoid.

G is inverted by way of its cofactors, which takes a single division. (The
condition number of any G that ends up being accepted is at most
TRICAL_AXIS_RATIO_MAX squared.) It is positive definite if its leading
principal minors are positive. The conditions are written so that a NaN fails
them.
*/
/* @implements REQ-FIT-009 */
static int _ellipsoid(const trical_wide_t theta[10], trical_wide_t centre[3],
trical_wide_t *gamma) {
    const trical_wide_t zero = (trical_wide_t)0.0;
    /* a quadric is only defined up to scale; make the trace of G one */
    const trical_wide_t scale =
        (trical_wide_t)1.0 / (theta[0] + theta[1] + theta[2]);
    const trical_wide_t xx = scale * theta[0];
    const trical_wide_t yy = scale * theta[1];
    const trical_wide_t zz = scale * theta[2];
    const trical_wide_t yz = scale * theta[3];
    const trical_wide_t xz = scale * theta[4];
    const trical_wide_t xy = scale * theta[5];
    const trical_wide_t q[3] = {
        scale * theta[6], scale * theta[7], scale * theta[8]
    };
    /* the cofactors of G and its determinant */
    const trical_wide_t c00 = (yy * zz) - (yz * yz);
    const trical_wide_t c01 = (yz * xz) - (xy * zz);
    const trical_wide_t c02 = (xy * yz) - (yy * xz);
    const trical_wide_t c11 = (xx * zz) - (xz * xz);
    const trical_wide_t c12 = (xy * xz) - (xx * yz);
    const trical_wide_t c22 = (xx * yy) - (xy * xy);
    const trical_wide_t det = (xx * c00) + (xy * c01) + (xz * c02);
    int rc = -1;

    if ((xx > zero) && (c22 > zero) && (det > zero)) {
        const trical_wide_t inverse = -(trical_wide_t)1.0 / det;
        trical_wide_t rho;

        centre[0] = ((c00 * q[0]) + (c01 * q[1]) + (c02 * q[2])) * inverse;
        centre[1] = ((c01 * q[0]) + (c11 * q[1]) + (c12 * q[2])) * inverse;
        centre[2] = ((c02 * q[0]) + (c12 * q[1]) + (c22 * q[2])) * inverse;

        /* if this is finite then so is the centre */
        rho = -(_dot3(q, centre) + (scale * theta[9]));
        if ((rho > zero) && (_wide_isfinite(rho) != 0)) {
            *gamma = scale / rho;
            rc = 0;
        }
    }

    return rc;
}

/*
The calibration that `quadric` amounts to: the centre c and the symmetric
positive definite A such that its zero set is |A (x - c)| = 1. As
A^2 = gamma G (see _ellipsoid), A = V diag(d) V', where the columns of V are
the eigenvectors of G; `d` are the principal scale factors.

Returns 0 on success, or -1 if `quadric` is not an ellipsoid of acceptable
shape and size.
*/
/* @implements REQ-FIT-009 */
static int _principal_axes(const trical_wide_t quadric[10],
trical_wide_t centre[3], trical_wide_t *gamma, trical_wide_t d[3],
trical_wide_t v[9]) {
    const trical_wide_t one = (trical_wide_t)1.0;
    const trical_wide_t ratio_max = (trical_wide_t)TRICAL_AXIS_RATIO_MAX;
    const trical_wide_t size_min = (trical_wide_t)TRICAL_SIZE_MIN;
    const trical_wide_t size_max = (trical_wide_t)TRICAL_SIZE_MAX;
    trical_wide_t g[9];
    trical_wide_t w[3];
    unsigned int i;
    int rc = -1;

    if (_ellipsoid(quadric, centre, gamma) == 0) {
        /* the upper triangle is all that is needed */
        g[0] = *gamma * quadric[0];
        g[1] = *gamma * quadric[5];
        g[2] = *gamma * quadric[4];
        g[4] = *gamma * quadric[1];
        g[5] = *gamma * quadric[3];
        g[8] = *gamma * quadric[2];
        trical_eigen_sym3(g, w, v);

        /*
        The principal scale factors are the reciprocals of the semi-axes. The
        normalised coordinates are scaled so that these are about 1 for the
        initial estimate; a fit that is wildly different (e.g. a nearly flat
        "ellipsoid" through a small patch of measurements, or a tiny one
        around a few of them) is not credible. Nor is one of extreme shape.
        */
        rc = 0;
        for (i = 0u; i < 3u; i++) {
            const trical_wide_t least = w[(i + 1u) % 3u] * ratio_max * ratio_max;

            if ((!((w[i] * size_max * size_max) > one)) ||
                    (!((w[i] * size_min * size_min) < one)) ||
                    (!(w[i] <= least)) ||
                    (!(w[(i + 2u) % 3u] <= least))) {
                rc = -1;
                break;
            }
            d[i] = trical_sqrt(w[i]);
        }
    }

    return rc;
}

/*
_trical_quadric_to_calibration
Finds the centre c and symmetric positive definite A such that the zero set
of `quadric` is |A (x - c)| = 1.

Returns 0 on success, or -1 if `quadric` is not an ellipsoid of acceptable
shape and size.
*/
/* @implements REQ-FIT-007, REQ-FIT-009 */
int _trical_quadric_to_calibration(const trical_wide_t quadric[10],
trical_wide_t centre[3], trical_wide_t a[9]) {
    trical_wide_t gamma;
    trical_wide_t d[3];
    trical_wide_t v[9];
    int rc;

    assert((quadric != NULL) && (centre != NULL) && (a != NULL));

    rc = _principal_axes(quadric, centre, &gamma, d, v);
    if (rc == 0) {
        _similarity3(v, d, a);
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
    trical_wide_t kv[9];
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

    _gram33(k, kv);
    trical_eigen_sym3(kv, w, v);
    _mul33(k, v, kv);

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
        u1[i] = kv[row + first];
        u2[i] = kv[row + second];
    }

    norm1 = trical_sqrt(_dot3(u1, u1));
    if ((norm1 > (trical_wide_t)0.0) && (_wide_isfinite(norm1) != 0)) {
        for (i = 0u; i < 3u; i++) {
            u1[i] /= norm1;
        }

        /* k v2 is orthogonal to k v1 already, but for rounding */
        dot = _dot3(u1, u2);
        for (i = 0u; i < 3u; i++) {
            u2[i] -= dot * u1[i];
        }
        norm2 = trical_sqrt(_dot3(u2, u2));
        if ((norm2 > (norm1 * TRICAL_WIDE_EPSILON * (trical_wide_t)64.0)) &&
                (_wide_isfinite(norm2) != 0)) {
            for (i = 0u; i < 3u; i++) {
                u2[i] /= norm2;
            }

            _cross3(u1, u2, u3);
            _cross3(v1, v2, v3);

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
        _gram33(a, ata);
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
  the prior quadric and c that of the solution. That is (c0, 1) times each
  row of [G, q], squared -- just as theta' N_T theta is 4 times the mean of
  (x, 1) times each row, squared.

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
    /*
    shape: the unit vector, in the Frobenius metric, of the prior G, times
    that metric (and zero for the elements of theta that are not in G)
    */
    trical_wide_t shape[10];
    /* size term, as a row vector */
    trical_wide_t size[10];
    /* bias term: (c0, 1), weighted; applies to each row of [G, q] */
    trical_wide_t bias[4];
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
static const trical_wide_t TRICAL_G_METRIC[10] = {
    (trical_wide_t)1.0, (trical_wide_t)1.0, (trical_wide_t)1.0,
    (trical_wide_t)2.0, (trical_wide_t)2.0, (trical_wide_t)2.0,
    (trical_wide_t)0.0, (trical_wide_t)0.0, (trical_wide_t)0.0,
    (trical_wide_t)0.0
};

/*
Sets the size term of `prior` for a solution whose centre is (near) `c`:
(tr G + kappa F(c)) / sqrt(3), with F(c) = xi(c) . theta.
*/
/* @implements REQ-FIT-014 */
static void _prior_size(_prior_t *prior, const trical_wide_t c[3]) {
    /* 1 / sqrt(3) */
    const trical_wide_t root = (trical_wide_t)0.57735026918962576451;
    const trical_wide_t kappa = prior->kappa * root;
    const trical_wide_t x = kappa * c[0];
    const trical_wide_t y = kappa * c[1];
    const trical_wide_t z = kappa * c[2];

    prior->size[0] = (x * c[0]) + root;
    prior->size[1] = (y * c[1]) + root;
    prior->size[2] = (z * c[2]) + root;
    prior->size[3] = (y + y) * c[2];
    prior->size[4] = (x + x) * c[2];
    prior->size[5] = (x + x) * c[1];
    prior->size[6] = x + x;
    prior->size[7] = y + y;
    prior->size[8] = z + z;
    prior->size[9] = kappa;
}

/*
Sets up the prior of `instance` about its current solution, given the mean
quadric basis `xi` of the measurements and the misfit `current` of that
solution. Returns 0 on success, or -1 if the prior or current quadric is not
an ellipsoid (which cannot happen unless something is corrupt).
*/
/* @implements REQ-FIT-014 */
static int _prior_init(const TRICAL_instance_t *instance,
const trical_wide_t xi[10], const _trical_misfit_t *current, _prior_t *prior,
trical_wide_t centre[3]) {
    const trical_wide_t *theta0 = instance->priv.quadric_prior;
    const trical_wide_t bias_range = (trical_wide_t)TRICAL_PRIOR_BIAS_RANGE;
    const trical_wide_t range2 = bias_range * bias_range;
    const trical_wide_t count = instance->priv.moments[0];
    trical_wide_t c0[3];
    trical_wide_t c[3];
    trical_wide_t gamma0;
    trical_wide_t gamma;
    trical_wide_t norm = (trical_wide_t)0.0;
    _trical_misfit_t initial;
    trical_wide_t kappa;
    trical_wide_t beta;
    unsigned int i;
    int rc = -1;

    if ((_ellipsoid(theta0, c0, &gamma0) == 0) &&
            (_ellipsoid(instance->priv.quadric, c, &gamma) == 0)) {
        (void)memcpy(centre, c, sizeof(c));
        prior->shape_boost = (trical_wide_t)1.0;
        prior->size_boost = (trical_wide_t)1.0;

        for (i = 0u; i < 10u; i++) {
            prior->shape[i] = TRICAL_G_METRIC[i] * theta0[i];
            norm += prior->shape[i] * theta0[i];
        }
        norm = trical_rsqrt(norm);
        for (i = 0u; i < 10u; i++) {
            prior->shape[i] *= norm;
        }

        kappa = gamma0 * (theta0[0] + theta0[1] + theta0[2]);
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
        _trical_misfit(instance->priv.moments, xi, theta0, &initial);

        /* rounding can leave a perfect fit slightly negative */
        if (initial.fit < (trical_wide_t)0.0) {
            initial.fit = (trical_wide_t)0.0;
        }

        beta = (trical_wide_t)0.0;
        prior->hold = (trical_wide_t)0.0;
        if ((initial.gradient2 > (trical_wide_t)0.0) &&
                (initial.fit >= (trical_wide_t)0.0)) {
            trical_wide_t evidence2 = initial.fit / initial.gradient2;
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

                if (current->gradient2 > (trical_wide_t)0.0) {
                    const trical_wide_t ratio =
                        (current->fit > (trical_wide_t)0.0) ?
                        (current->fit / current->gradient2) :
                        (trical_wide_t)0.0;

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

        for (i = 0u; i < 3u; i++) {
            prior->bias[i] = beta * c0[i];
        }
        prior->bias[3] = beta;

        rc = 0;
    }

    return rc;
}

/* y = Q theta for the prior matrix Q */
/* @implements REQ-FIT-014 */
static void _prior_product(const _prior_t *prior,
const trical_wide_t theta[10], trical_wide_t y[10]) {
    const trical_wide_t size = prior->size_boost * _dot10(prior->size, theta);
    const trical_wide_t projection = _dot10(prior->shape, theta);
    unsigned int i;
    unsigned int j;

    for (i = 0u; i < 10u; i++) {
        y[i] = (size * prior->size[i]) +
               (prior->shape_boost * ((TRICAL_G_METRIC[i] * theta[i]) -
                                      (projection * prior->shape[i])));
    }
    for (i = 0u; i < 3u; i++) {
        const unsigned char *index = TRICAL_Q_INDEX[i];
        trical_wide_t bias = (trical_wide_t)0.0;

        for (j = 0u; j < 4u; j++) {
            bias += prior->bias[j] * theta[index[j]];
        }
        for (j = 0u; j < 4u; j++) {
            y[index[j]] += bias * prior->bias[j];
        }
    }
}

/*
The Rayleigh quotient theta' M theta / theta' N theta of a solution with the
given misfit: an estimate of the variance of the measurement noise, if theta
fits the measurements as well as an ellipsoid can. Zero if it is not positive.
*/
/* @implements REQ-FIT-015 */
static trical_wide_t _quotient(const _trical_misfit_t *misfit) {
    const trical_wide_t norm = misfit->gradient2 + misfit->hyper;

    return ((misfit->fit > (trical_wide_t)0.0) &&
            (norm > (trical_wide_t)0.0)) ?
           (misfit->fit / norm) : (trical_wide_t)0.0;
}

/*
Works out, from the misfit `current` of the current solution, the two numbers
that define the next eigenproblem (see _trical_refit): the noise correction
`lambda` and the weight of the prior.
*/
/* @implements REQ-FIT-015 */
static void _regularisation(const TRICAL_instance_t *instance,
const _trical_misfit_t *current, const _prior_t *prior, trical_wide_t *lambda,
trical_wide_t *weight) {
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

    *lambda = _quotient(current);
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
    const trical_wide_t size = weight * prior->size_boost;
    const trical_wide_t shape = weight * prior->shape_boost;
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

        /*
        M and the size and shape terms, each of these two being a vector times
        itself but for the diagonal; only the lower triangle is needed
        */
        for (i = 0u; i < 10u; i++) {
            const unsigned char *index = TRICAL_M_INDEX[i];
            const trical_wide_t m = TRICAL_XI_COEF[i] * scale;
            const trical_wide_t s = size * prior->size[i];
            const trical_wide_t g = prior->shape[i];

            for (j = 0u; j <= i; j++) {
                c[(i * 10u) + j] = (m * TRICAL_XI_COEF[j] * sums[index[j]]) +
                                   ((s * prior->size[j]) -
                                    (shape * (g * prior->shape[j])));
            }
            c[(i * 10u) + i] += *shift + (shape * TRICAL_G_METRIC[i]);
        }

        /*
        The bias term and - lambda N_T: 4x4 matrices that apply to each row
        of [G, q] alike (see TRICAL_Q_INDEX).
        */
        for (i = 0u; i < 4u; i++) {
            for (j = 0u; j <= i; j++) {
                const trical_wide_t value =
                    (weight * prior->bias[i] * prior->bias[j]) -
                    (((i == j) ? (trical_wide_t)4.0 : (trical_wide_t)2.0) *
                     lambda * xi[TRICAL_Q_INDEX[i][j]]);

                for (k = 0u; k < 3u; k++) {
                    const unsigned int p = TRICAL_Q_INDEX[k][i];
                    const unsigned int q = TRICAL_Q_INDEX[k][j];

                    c[(p > q) ? ((p * 10u) + q) : ((q * 10u) + p)] += value;
                }
            }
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
(see _prior_t) with misfit `current`, and lambda is `correction`, or the
Rayleigh quotient theta' M theta / theta' N theta of the current solution if
`correction` is negative (in either case subject to the limits in
_regularisation). That is an ordinary symmetric eigenproblem, solved by
inverse iteration from the current solution.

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
const trical_wide_t xi[10], const _trical_misfit_t *current,
trical_wide_t correction, _prior_t *prior,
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
    trical_wide_t gamma;
    trical_wide_t probe_shift = (trical_wide_t)0.0;
    unsigned int i;
    unsigned int attempt = 0u;
    unsigned int recentred = 0u;
    int probed = 0;
    int done = 0;
    int rc = -1;

    if (_prior_init(instance, xi, current, prior, base) == 0) {
        (void)memcpy(about, base, sizeof(about));
        _regularisation(instance, current, prior, lambda, weight);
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
                if (_ellipsoid(theta, found, &gamma) == 0) {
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
                            (_trical_quadric_to_calibration(theta, found,
                                                            a) == 0)) {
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
                    (_trical_quadric_to_calibration(theta, centre, a) == 0)) {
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
            (_trical_quadric_to_calibration(instance->priv.quadric, centre,
                                            a) == 0)) {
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
    _trical_misfit_t current;
    _trical_misfit_t misfit;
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

        _trical_misfit(instance->priv.moments, xi, instance->priv.quadric, &current);
        if (_fit_step(instance, xi, &current, -(trical_wide_t)1.0, &prior, c,
                      theta, centre, a, &lambda, &weight, &change, &shift,
                      &budget) == 0) {
            const trical_wide_t correction = lambda;
            trical_wide_t quotient;

            fit_ok = 1;
            _trical_misfit(instance->priv.moments, xi, theta, &misfit);
            quotient = _quotient(&misfit);
            if (quotient <
                    ((trical_wide_t)TRICAL_CORRECTION_REPEAT * correction)) {
                if (_fit_step(instance, xi, &current, quotient, &prior, c,
                              theta, centre, a, &lambda, &weight, &change,
                              &shift, &budget) == 0) {
                    _trical_misfit(instance->priv.moments, xi, theta, &misfit);
                } else {
                    fit_ok = 0;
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
                /* rounding can leave a perfect fit slightly negative */
                const trical_wide_t fit =
                    (misfit.fit > (trical_wide_t)0.0) ?
                    misfit.fit : (trical_wide_t)0.0;
                trical_wide_t estimate = -(trical_wide_t)1.0;

                if (misfit.gradient2 > (trical_wide_t)0.0) {
                    /* nine parameters were fitted */
                    estimate = trical_sqrt(((fit / misfit.gradient2) * count) /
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
                    trical_wide_t penalty;

                    _prior_product(&prior, theta, g);
                    penalty = _dot10(theta, g);
                    for (i = 0u; i < 10u; i++) {
                        g[i] = weight * (g[i] - (penalty * theta[i]));
                    }

                    if (_factorise(instance->priv.moments, xi, &prior, lambda,
                                   weaker * weight, c, &shift, &budget) == 0) {
                        /* g' C_e^-1 g = |L^-1 g|^2 */
                        trical_cholesky_forward(c, 10u, g);

                        if ((((trical_wide_t)1.0 - weaker) *
                             ((trical_wide_t)1.0 - weaker) *
                             _dot10(g, g)) <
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
Sets `variance` to factor y' C^-1 y, where `c` is the Cholesky factor of C, if
that is a number. Overwrites `y`.
*/
/* @implements REQ-FIT-020 */
static void _variance_set(float *variance, trical_wide_t factor,
const trical_wide_t c[100], trical_wide_t y[10]) {
    trical_wide_t value;

    trical_cholesky_forward(c, 10u, y);
    value = factor * _dot10(y, y);

    /* written so that a NaN leaves what was there in place */
    if (value >= (trical_wide_t)0.0) {
        *variance = (_wide_isfloat(value) != 0) ? (float)value : FLT_MAX;
    }
}

/*
_trical_variance
Writes approximate variances of the elements of `state` to `variance`.

To first order the covariance of the unit quadric vector theta is
    (s^2 theta' N_T theta / count) (M - lambda N)^+
(cf. [1], eq. 67, with the weights replaced by their mean), where ^+ is the
inverse on the complement of theta. The variance of an element of the state
is that covariance between two copies of y, its derivatives with respect to
theta. The state does not depend on the size of theta, so y is orthogonal to
theta, and the inverse of the whole matrix C will do for ^+. With C = L L',
y' C^-1 y = |L^-1 y|^2.

The derivatives follow from gamma F(x) = |A (x - c)|^2 - 1 (see _ellipsoid).

- The gradient G c + q is zero at the centre, so if theta changes by dtheta
  then dc = -G^-1 (dG c + dq).

- F(c) = -1 / gamma, so dgamma / gamma = gamma xi(c) . dtheta. As A^2 =
  gamma G, that changes A by half as much; and the change of G by dA such that
  dA A + A dA = gamma dG. Along the principal axes, where A = diag(d), the
  latter is to divide element (j, k) of gamma dG by d[j] + d[k].

- The scale matrix is I + D = R A but for a constant factor, and the rotation
  R is held fixed, so d(I + D) = (I + D) A^-1 dA.
*/
/* @implements REQ-FIT-018 */
void _trical_variance(const TRICAL_instance_t *instance,
float variance[TRICAL_STATE_DIM]) {
    trical_wide_t c[100];
    trical_wide_t xi[10];
    trical_wide_t centre[3];
    trical_wide_t d[3];
    trical_wide_t v[9];
    trical_wide_t gamma;
    trical_wide_t count;
    trical_wide_t factor;
    trical_wide_t lambda;
    trical_wide_t weight;
    trical_wide_t shift;
    _trical_misfit_t misfit;
    _prior_t prior;
    unsigned int i;
    unsigned int j;
    unsigned int k;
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
        const trical_wide_t *theta = instance->priv.quadric;
        const trical_wide_t noise = _noise_assumed(instance);

        _trical_basis_mean(instance->priv.moments, xi);
        shift = (trical_wide_t)instance->priv.shift;
        _trical_misfit(instance->priv.moments, xi, theta, &misfit);
        factor = (noise * noise * misfit.gradient2) / count;
        if (_prior_init(instance, xi, &misfit, &prior, centre) == 0) {
            _regularisation(instance, &misfit, &prior, &lambda, &weight);
            if ((_factorise(instance->priv.moments, xi, &prior, lambda, weight,
                            c, &shift, &budget) == 0) &&
                    (factor > (trical_wide_t)0.0) &&
                    (_wide_isfinite(factor) != 0) &&
                    (_principal_axes(theta, centre, &gamma, d, v) == 0)) {
                trical_wide_t p[9];
                trical_wide_t q[9];
                trical_wide_t w[9];
                trical_wide_t vt[9];
                trical_wide_t x[9];
                trical_wide_t y[10];

                /* the bias: -scale G^-1 (dG c + dq) */
                for (i = 0u; i < 3u; i++) {
                    w[i] = (gamma * (trical_wide_t)instance->priv.scale) /
                           (d[i] * d[i]);
                }
                _similarity3(v, w, p);
                for (i = 0u; i < 3u; i++) {
                    (void)memset(y, 0, sizeof(y));
                    for (j = 0u; j < 3u; j++) {
                        const trical_wide_t g = p[(i * 3u) + j];

                        for (k = 0u; k < 3u; k++) {
                            y[TRICAL_Q_INDEX[j][k]] += g * centre[k];
                        }
                        y[6u + j] = g;
                    }
                    _variance_set(&variance[i], factor, c, y);
                }

                /*
                The scale matrix: (I + D) A^-1 dA = P (W * (V' gamma dG V)) V',
                where P = (I + D) V diag(1 / d), W = 1 / (d[j] + d[k]), and *
                is by element. In element (i, j) of that, dG is multiplied by
                z = V diag(p) W diag(v) V', p and v being row i of P and row j
                of V.
                */
                _basis(centre, xi);
                for (i = 0u; i < 9u; i++) {
                    q[i] = (trical_wide_t)instance->state[3u + i] +
                           (((i % 4u) == 0u) ? (trical_wide_t)1.0 :
                            (trical_wide_t)0.0);
                    w[i] = gamma / (d[i / 3u] + d[i % 3u]);
                    vt[i] = v[((i % 3u) * 3u) + (i / 3u)];
                }
                _mul33(q, v, p);
                for (i = 0u; i < 9u; i++) {
                    p[i] /= d[i % 3u];
                }

                for (j = 0u; j < 3u; j++) {
                    trical_wide_t right[9];

                    for (k = 0u; k < 9u; k++) {
                        x[k] = w[k] * v[(j * 3u) + (k % 3u)];
                    }
                    _mul33(x, vt, right);

                    for (i = 0u; i < 3u; i++) {
                        const unsigned int row = i * 3u;
                        const trical_wide_t half = (trical_wide_t)0.5 * gamma *
                                                   q[row + j];
                        trical_wide_t z[9];

                        for (k = 0u; k < 9u; k++) {
                            x[k] = v[k] * p[row + (k % 3u)];
                        }
                        _mul33(x, right, z);

                        for (k = 0u; k < 10u; k++) {
                            y[k] = half * xi[k];
                        }
                        for (k = 0u; k < 9u; k++) {
                            y[TRICAL_Q_INDEX[k / 3u][k % 3u]] += z[k];
                        }
                        _variance_set(&variance[3u + row + j], factor, c, y);
                    }
                }
            }
        }
    }
}
