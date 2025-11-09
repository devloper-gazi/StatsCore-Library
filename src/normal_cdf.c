/**
 * @file normal_cdf.c
 * @brief Implementation of normal cumulative distribution function
 *
 * Uses rational function approximations for high accuracy
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

/**
 * @brief Rational approximation for normal CDF in central region
 *
 * Hart's algorithm 5666 for erf, adapted for Φ
 */
static double normal_cdf_rational(double x) {
    /* Φ(x) = 0.5 + 0.5 * erf(x/√2) */
    double t = x * M_SQRT1_2; /* x / sqrt(2) */

    /* Rational approximation for erf */
    static const double a[] = {
        1.161110663653770e-002,
        3.951404679838207e-001,
        2.846603853776254e+001,
        1.887426188426510e+002,
        3.209377589138469e+003
    };

    static const double b[] = {
        1.767766952966369e-001,
        8.344316438579620e+000,
        1.725514762600375e+002,
        1.813893686502485e+003,
        8.044716608901563e+003
    };

    double x2 = t * t;
    double num = ((((a[4] * x2 + a[3]) * x2 + a[2]) * x2 + a[1]) * x2 + a[0]) * t;
    double den = (((b[3] * x2 + b[2]) * x2 + b[1]) * x2 + b[0]) * x2 + 1.0;

    return 0.5 + num / den;
}

/**
 * @brief Asymptotic expansion for normal CDF in tail
 */
static double normal_cdf_tail(double x) {
    if (x > 8.0) {
        return 1.0;
    }
    if (x < -8.0) {
        return 0.0;
    }

    /* Use asymptotic expansion: Φ(x) ≈ 1 - φ(x) * (1/x - 1/x³ + ...) */
    double x2 = x * x;
    double phi = exp(-0.5 * x2) / sqrt(2.0 * M_PI);

    if (x > 0.0) {
        /* Upper tail: use continued fraction for erfc */
        double a = 1.0;
        double b = x;
        double c = x;
        double d = x * x + 1.0;

        for (int i = 1; i < 20; i++) {
            double ai = i * (i % 2 == 0 ? 1.0 : -1.0);
            a = a * ai + b * x;
            b = b * ai + d * x;
            c = c * ai + a;
            d = d * ai + b;

            if (fabs(c / d - x) < DBL_EPSILON) {
                break;
            }
        }

        return 1.0 - phi * sqrt(2.0 / M_PI) / c * d;
    } else {
        /* Lower tail: use symmetry */
        return 1.0 - normal_cdf_tail(-x);
    }
}

double statscore_normal_cdf(double x) {
    /* Handle special cases */
    if (statscore_isnan(x)) {
        errno = EDOM;
        return NAN;
    }

    if (statscore_isinf(x)) {
        return x > 0.0 ? 1.0 : 0.0;
    }

    /* Choose method based on |x| */
    if (fabs(x) < 6.0) {
        return normal_cdf_rational(x);
    } else {
        return normal_cdf_tail(x);
    }
}

float statscore_normal_cdf_f(float x) {
    return (float)statscore_normal_cdf((double)x);
}
