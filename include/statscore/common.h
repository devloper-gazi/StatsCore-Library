/**
 * @file common.h
 * @brief Common utility functions and constants for StatsCore
 */

#ifndef STATSCORE_COMMON_H
#define STATSCORE_COMMON_H

#include "config.h"
#include <math.h>
#include <float.h>
#include <errno.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Mathematical constants */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_E
#define M_E 2.71828182845904523536
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_SQRT1_2
#define M_SQRT1_2 0.70710678118654752440
#endif

#define STATSCORE_SQRTPI 1.77245385090551602729816748334
#define STATSCORE_LOG2PI 1.83787706640934548356
#define STATSCORE_LOGSQRT2PI 0.91893853320467274178
#define STATSCORE_EULER_GAMMA 0.5772156649015328606065

/* Error codes */
typedef enum {
    STATSCORE_SUCCESS = 0,
    STATSCORE_ERROR_DOMAIN = 1,      /* Domain error (invalid input) */
    STATSCORE_ERROR_RANGE = 2,       /* Range error (result overflow/underflow) */
    STATSCORE_ERROR_CONVERGENCE = 3, /* Convergence failure */
    STATSCORE_ERROR_PRECISION = 4,   /* Loss of precision */
    STATSCORE_ERROR_INVALID = 5      /* Invalid parameter */
} statscore_error_t;

/* Return codes for functions */
typedef struct {
    double value;
    statscore_error_t error;
} statscore_result_t;

typedef struct {
    float value;
    statscore_error_t error;
} statscore_result_f_t;

/* Utility functions */

/**
 * @brief Check if a value is NaN
 */
STATSCORE_INLINE int statscore_isnan(double x) {
    return x != x;
}

/**
 * @brief Check if a value is infinite
 */
STATSCORE_INLINE int statscore_isinf(double x) {
    return !statscore_isnan(x) && statscore_isnan(x - x);
}

/**
 * @brief Check if a value is finite
 */
STATSCORE_INLINE int statscore_isfinite(double x) {
    return !statscore_isnan(x) && !statscore_isinf(x);
}

/**
 * @brief Set errno and return NaN
 */
STATSCORE_INLINE double statscore_set_error(int err) {
    errno = err;
    return NAN;
}

/**
 * @brief Safely compute log(1 + x) for small x
 */
STATSCORE_API double statscore_log1p(double x);

/**
 * @brief Safely compute exp(x) - 1 for small x
 */
STATSCORE_API double statscore_expm1(double x);

/**
 * @brief Compute log of gamma function
 */
STATSCORE_API double statscore_lgamma(double x);

/**
 * @brief Compute beta function B(a,b) = Γ(a)Γ(b)/Γ(a+b)
 */
STATSCORE_API double statscore_beta(double a, double b);

/**
 * @brief Compute log of beta function
 */
STATSCORE_API double statscore_lbeta(double a, double b);

/**
 * @brief Polynomial evaluation using Horner's method
 */
STATSCORE_API double statscore_polyeval(const double *coef, int n, double x);

/**
 * @brief Rational function evaluation P(x)/Q(x)
 */
STATSCORE_API double statscore_rateval(const double *num, int nnum,
                                        const double *den, int nden, double x);

#ifdef __cplusplus
}
#endif

#endif /* STATSCORE_COMMON_H */
