/**
 * @file normal_cdf_inv.c
 * @brief Implementation of inverse normal CDF (quantile function)
 *
 * Uses Beasley-Springer-Moro algorithm with Halley refinement
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

/**
 * @brief Rational approximation for central region
 *
 * Beasley-Springer-Moro algorithm
 */
static double normal_cdf_inv_central(double p) {
    /* Coefficients for rational approximation */
    static const double a[] = {
        -3.969683028665376e+01,
         2.209460984245205e+02,
        -2.759285104469687e+02,
         1.383577518672690e+02,
        -3.066479806614716e+01,
         2.506628277459239e+00
    };

    static const double b[] = {
        -5.447609879822406e+01,
         1.615858368580409e+02,
        -1.556989798598866e+02,
         6.680131188771972e+01,
        -1.328068155288572e+01
    };

    double q = p - 0.5;
    double r = q * q;

    double num = ((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5];
    double den = ((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0;

    return q * num / den;
}

/**
 * @brief Rational approximation for tail region
 */
static double normal_cdf_inv_tail(double p) {
    /* Coefficients for tail approximation */
    static const double c[] = {
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
         4.374664141464968e+00,
         2.938163982698783e+00
    };

    static const double d[] = {
         7.784695709041462e-03,
         3.224671290700398e-01,
         2.445134137142996e+00,
         3.754408661907416e+00
    };

    double q = (p < 0.5) ? p : (1.0 - p);
    double r = sqrt(-log(q));

    double num = ((((c[0] * r + c[1]) * r + c[2]) * r + c[3]) * r + c[4]) * r + c[5];
    double den = (((d[0] * r + d[1]) * r + d[2]) * r + d[3]) * r + 1.0;

    double x = num / den;

    if (p < 0.5) {
        return -x;
    } else {
        return x;
    }
}

/**
 * @brief Halley's method refinement
 */
static double normal_cdf_inv_refine(double x, double p) {
    /* One iteration of Halley's method for refinement */
    const double sqrt2pi = sqrt(2.0 * M_PI);

    for (int i = 0; i < 2; i++) {
        double x2 = x * x;
        double phi = exp(-0.5 * x2) / sqrt2pi;
        double Phi = statscore_normal_cdf(x);

        double error = Phi - p;

        if (fabs(error) < DBL_EPSILON * 10.0) {
            break;
        }

        if (phi == 0.0) {
            break;
        }

        /* Halley's method: x_new = x - f/f' * (1 - f*f''/2f'^2)^(-1) */
        double dx = error / phi;
        double ddx = x * dx;

        x = x - dx / (1.0 + 0.5 * ddx);
    }

    return x;
}

double statscore_normal_cdf_inv(double p) {
    /* Input validation */
    if (p < 0.0 || p > 1.0) {
        errno = EDOM;
        return NAN;
    }

    /* Boundary cases */
    if (p == 0.0) return -INFINITY;
    if (p == 1.0) return INFINITY;

    /* Handle extreme values */
    if (p < DBL_EPSILON) {
        return -38.5; /* Approximate for double precision */
    }
    if (p > 1.0 - DBL_EPSILON) {
        return 38.5;
    }

    /* Choose method based on p */
    double x;
    if (p > 0.0465 && p < 0.9535) {
        /* Central region: use Beasley-Springer-Moro */
        x = normal_cdf_inv_central(p);
    } else {
        /* Tail region: use different approximation */
        x = normal_cdf_inv_tail(p);
    }

    /* Refine using Halley's method */
    x = normal_cdf_inv_refine(x, p);

    return x;
}

float statscore_normal_cdf_inv_f(float p) {
    return (float)statscore_normal_cdf_inv((double)p);
}
