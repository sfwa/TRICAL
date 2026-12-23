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

#ifndef TRICAL_LINALG_H
#define TRICAL_LINALG_H

/*
Small dense linear algebra kernels in the "wide" floating-point type, for
the handful of fixed-size problems TRICAL solves. All matrices are row-major.
*/

/*
Build without <math.h> / libm when TRICAL_NO_LIBM is non-zero. On targets
with hardware FP square-root instructions compiled with -fno-math-errno,
trical_sqrtf/trical_sqrt lower directly to __builtin_sqrtf/__builtin_sqrt
(single hardware instruction, zero libm dependency); otherwise the portable
IEEE-754 software helpers in src/fit.c (_trical_sqrtf, _trical_rsqrtf, and
_trical_sqrtd) are used.
*/
/* @implements REQ-LA-002, CON-001, CON-004 */
#ifndef TRICAL_NO_LIBM
#define TRICAL_NO_LIBM 0
#endif

#ifndef TRICAL_HAVE_HW_SQRTF
#if (defined(__GNUC__) || defined(__clang__)) && defined(__NO_MATH_ERRNO__)
#if defined(__ARM_FP) && ((__ARM_FP & 4) != 0)
#define TRICAL_HAVE_HW_SQRTF 1
#elif defined(__aarch64__) || defined(__SSE__)
#define TRICAL_HAVE_HW_SQRTF 1
#elif defined(__riscv_flen) && (__riscv_flen >= 32)
#define TRICAL_HAVE_HW_SQRTF 1
#else
#define TRICAL_HAVE_HW_SQRTF 0
#endif
#else
#define TRICAL_HAVE_HW_SQRTF 0
#endif
#endif

#ifndef TRICAL_HAVE_HW_SQRTD
#if (defined(__GNUC__) || defined(__clang__)) && defined(__NO_MATH_ERRNO__)
#if defined(__ARM_FP) && ((__ARM_FP & 8) != 0)
#define TRICAL_HAVE_HW_SQRTD 1
#elif defined(__aarch64__) || defined(__SSE2__)
#define TRICAL_HAVE_HW_SQRTD 1
#elif defined(__riscv_flen) && (__riscv_flen >= 64)
#define TRICAL_HAVE_HW_SQRTD 1
#else
#define TRICAL_HAVE_HW_SQRTD 0
#endif
#else
#define TRICAL_HAVE_HW_SQRTD 0
#endif
#endif

#if !TRICAL_NO_LIBM
#include <math.h>
#endif

#include "TRICAL.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef TRICAL_WIDE_TYPE trical_wide_t;

/*
Compile-time indicator for single-precision wide sums (TRICAL_WIDE_TYPE=float).
*/
/* @implements REQ-LA-001, CON-004 */
#ifndef TRICAL_WIDE_IS_FLOAT
#define TRICAL_WIDE_TAG_float  1
#define TRICAL_WIDE_TAG_double 0
#define TRICAL_WIDE_CAT_(a, b) a##b
#define TRICAL_WIDE_CAT(a, b)  TRICAL_WIDE_CAT_(a, b)
#define TRICAL_WIDE_IS_FLOAT   TRICAL_WIDE_CAT(TRICAL_WIDE_TAG_, TRICAL_WIDE_TYPE)
#endif

#if TRICAL_NO_LIBM
/* Portable IEEE-754 software sqrt/rsqrt helpers implemented in src/fit.c. */
/* @implements REQ-LA-002, CON-001, CON-004 */
#if !TRICAL_HAVE_HW_SQRTF
float _trical_sqrtf(float x);
float _trical_rsqrtf(float x);
#endif
#if !TRICAL_WIDE_IS_FLOAT && !TRICAL_HAVE_HW_SQRTD
double _trical_sqrtd(double x);
#endif
#endif

/* Single-precision square root, reciprocal square root, and absolute value. */
/* @implements REQ-LA-002, CON-001, CON-004 */
static inline float trical_sqrtf(float x) {
#if TRICAL_NO_LIBM
#if TRICAL_HAVE_HW_SQRTF
    return __builtin_sqrtf(x);
#else
    return _trical_sqrtf(x);
#endif
#else
    return sqrtf(x);
#endif
}

/* @implements REQ-LA-002, CON-001, CON-004 */
static inline float trical_rsqrtf(float x) {
#if TRICAL_NO_LIBM && !TRICAL_HAVE_HW_SQRTF
    return _trical_rsqrtf(x);
#else
    return 1.0f / trical_sqrtf(x);
#endif
}

/* @implements REQ-LA-002 */
static inline float trical_absf(float x) {
    return (x < 0.0f) ? -x : x;
}

/* Square root, reciprocal square root, and absolute value in the wide type. */
/* @implements REQ-LA-002, CON-001, CON-004 */
static inline trical_wide_t trical_sqrt(trical_wide_t x) {
#if TRICAL_WIDE_IS_FLOAT
    return (trical_wide_t)trical_sqrtf((float)x);
#elif TRICAL_NO_LIBM
#if TRICAL_HAVE_HW_SQRTD
    return (trical_wide_t)__builtin_sqrt((double)x);
#else
    return (trical_wide_t)_trical_sqrtd((double)x);
#endif
#else
    return (trical_wide_t)sqrt((double)x);
#endif
}

/* @implements REQ-LA-002, CON-001, CON-004 */
static inline trical_wide_t trical_rsqrt(trical_wide_t x) {
#if TRICAL_WIDE_IS_FLOAT
    return (trical_wide_t)trical_rsqrtf((float)x);
#else
    return (trical_wide_t)1.0 / trical_sqrt(x);
#endif
}

/* @implements REQ-LA-002 */
static inline trical_wide_t trical_abs(trical_wide_t x) {
    return (x < (trical_wide_t)0.0) ? -x : x;
}

/*
trical_cholesky
In-place Cholesky factorisation of the symmetric positive definite `n` x `n`
matrix `a`. Only the lower triangle of `a` is read; on success it holds L
such that L L^T = a (the strict upper triangle is left as it was), but with
the reciprocals of the diagonal elements of L in place of the elements
themselves: that is how trical_cholesky_solve uses them, and a division costs
as much as a dozen multiplications.

Returns 0 on success, and -1 if `a` is not (numerically) positive definite,
in which case its contents are unspecified.
*/
/* @implements REQ-LA-003 */
static inline int trical_cholesky(trical_wide_t *a, unsigned int n) {
    unsigned int i;
    unsigned int j;
    unsigned int k;
    int rc = 0;

    for (j = 0u; j < n; j++) {
        trical_wide_t d = a[(j * n) + j];
        trical_wide_t r;

        for (k = 0u; k < j; k++) {
            d -= a[(j * n) + k] * a[(j * n) + k];
        }
        /* written so that a NaN pivot is rejected as well */
        if (!(d > (trical_wide_t)0.0)) {
            rc = -1;
            break;
        }
        r = trical_rsqrt(d);
        a[(j * n) + j] = r;

        for (i = j + 1u; i < n; i++) {
            trical_wide_t s = a[(i * n) + j];

            for (k = 0u; k < j; k++) {
                s -= a[(i * n) + k] * a[(j * n) + k];
            }
            a[(i * n) + j] = s * r;
        }
    }

    return rc;
}

/*
trical_cholesky_forward
Forward substitution: solves L y = b in place, given the factor L produced by
trical_cholesky in the lower triangle of `l`. On entry `x` holds b; on return
it holds y, whose squared norm is b^T (L L^T)^-1 b.
*/
/* @implements REQ-LA-004 */
static inline void trical_cholesky_forward(const trical_wide_t *l,
unsigned int n, trical_wide_t *x) {
    unsigned int i;
    unsigned int k;

    for (i = 0u; i < n; i++) {
        trical_wide_t s = x[i];

        for (k = 0u; k < i; k++) {
            s -= l[(i * n) + k] * x[k];
        }
        x[i] = s * l[(i * n) + i];
    }
}

/*
trical_cholesky_solve
Solves (L L^T) x = b in place, given the factor L produced by trical_cholesky
in the lower triangle of `l`. On entry `x` holds b; on return it holds x.
*/
/* @implements REQ-LA-004 */
static inline void trical_cholesky_solve(const trical_wide_t *l,
unsigned int n, trical_wide_t *x) {
    unsigned int i;
    unsigned int k;

    trical_cholesky_forward(l, n, x);

    /* back substitution: L^T x = y */
    for (i = n; i > 0u; i--) {
        const unsigned int row = i - 1u;
        trical_wide_t s = x[row];

        for (k = row + 1u; k < n; k++) {
            s -= l[(k * n) + row] * x[k];
        }
        x[row] = s * l[(row * n) + row];
    }
}

/*
trical_eigen_sym3
Eigen-decomposition of the symmetric 3x3 matrix `a` by cyclic Jacobi
rotations: on return `w` holds the eigenvalues (in no particular order) and
the columns of `v` the corresponding orthonormal eigenvectors, so that
a = v diag(w) v^T. Only the upper triangle of `a` is read; `a` is not
modified.

The iteration count is bounded, and the result is finite whenever the input
is.
*/
/* @implements REQ-LA-005 */
static inline void trical_eigen_sym3(const trical_wide_t a[9],
trical_wide_t w[3], trical_wide_t v[9]) {
    /* off-diagonal elements; m[i] is the one in neither row nor column i */
    trical_wide_t m[3];
    unsigned int sweep;
    unsigned int i;

    w[0] = a[0];
    w[1] = a[4];
    w[2] = a[8];
    m[0] = a[5];
    m[1] = a[2];
    m[2] = a[1];

    v[0] = (trical_wide_t)1.0;
    v[1] = (trical_wide_t)0.0;
    v[2] = (trical_wide_t)0.0;
    v[3] = (trical_wide_t)0.0;
    v[4] = (trical_wide_t)1.0;
    v[5] = (trical_wide_t)0.0;
    v[6] = (trical_wide_t)0.0;
    v[7] = (trical_wide_t)0.0;
    v[8] = (trical_wide_t)1.0;

    /*
    Cyclic Jacobi converges quadratically; for a 3x3 matrix 5 or 6 sweeps
    reach working precision, in single or double precision alike.
    */
    for (sweep = 0u; sweep < 12u; sweep++) {
        trical_wide_t off = trical_abs(m[2]) + trical_abs(m[1]) +
                            trical_abs(m[0]);
        trical_wide_t diag = trical_abs(w[0]) + trical_abs(w[1]) +
                             trical_abs(w[2]);

        /* done once the off-diagonal part no longer registers */
        if ((diag + off) == diag) {
            break;
        }

        for (i = 3u; i > 0u; i--) {
            /* r is left out of the rotation in the plane of p and q */
            const unsigned int r = i - 1u;
            const unsigned int p =
                (r == 0u) ? (unsigned int)1u : (unsigned int)0u;
            const unsigned int q =
                (r == 2u) ? (unsigned int)1u : (unsigned int)2u;
            const trical_wide_t apq = m[r];
            trical_wide_t theta;
            trical_wide_t t;
            trical_wide_t c;
            trical_wide_t s;
            trical_wide_t tmp;
            unsigned int k;

            if (apq == (trical_wide_t)0.0) {
                continue;
            }

            /*
            Rotation angle that zeroes the element (p, q): t = tan(angle) is
            the smaller root of t^2 + 2 t theta - 1 = 0.
            */
            theta = (w[q] - w[p]) / (apq + apq);
            t = (trical_wide_t)1.0 /
                (trical_abs(theta) +
                 trical_sqrt((theta * theta) + (trical_wide_t)1.0));
            if (theta < (trical_wide_t)0.0) {
                t = -t;
            }
            c = trical_rsqrt((t * t) + (trical_wide_t)1.0);
            s = t * c;

            w[p] -= t * apq;
            w[q] += t * apq;
            m[r] = (trical_wide_t)0.0;

            /* elements (r, p) and (r, q) */
            tmp = m[q];
            m[q] = (c * tmp) - (s * m[p]);
            m[p] = (s * tmp) + (c * m[p]);

            for (k = 0u; k < 9u; k += 3u) {
                tmp = v[k + p];
                v[k + p] = (c * tmp) - (s * v[k + q]);
                v[k + q] = (s * tmp) + (c * v[k + q]);
            }
        }
    }
}

/* 3x3 determinant */
/* @implements REQ-LA-006 */
static inline trical_wide_t trical_det3(const trical_wide_t a[9]) {
    return (a[0] * ((a[4] * a[8]) - (a[5] * a[7]))) -
           (a[1] * ((a[3] * a[8]) - (a[5] * a[6]))) +
           (a[2] * ((a[3] * a[7]) - (a[4] * a[6])));
}

#ifdef __cplusplus
}
#endif

#endif
