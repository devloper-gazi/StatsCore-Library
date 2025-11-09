/**
 * @file incomplete_gamma.c
 * @brief Implementation of incomplete gamma function P(s,x)
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

#define MAX_ITER 200

/**
 * @brief Series expansion for incomplete gamma (lower)
 *
 * Used when x < s+1
 */
static double incomplete_gamma_series(double s, double x) {
    if (x <= 0.0) {
        return 0.0;
    }

    /* Compute prefix: x^s * e^(-x) / Γ(s) */
    double lnprefix = s * log(x) - x - statscore_lgamma(s);
    double prefix = exp(lnprefix);

    /* Series: sum of x^k / (s+k) */
    double sum = 1.0 / s;
    double term = 1.0 / s;

    for (int k = 1; k < MAX_ITER; k++) {
        term *= x / (s + k);
        sum += term;

        if (fabs(term / sum) < DBL_EPSILON) {
            break;
        }
    }

    return prefix * sum;
}

/**
 * @brief Continued fraction for incomplete gamma (upper)
 *
 * Used when x >= s+1
 */
static double incomplete_gamma_cf(double s, double x) {
    const double eps = DBL_EPSILON;

    /* Compute prefix: x^s * e^(-x) / Γ(s) */
    double lnprefix = s * log(x) - x - statscore_lgamma(s);
    double prefix = exp(lnprefix);

    /* Modified Lentz's method for continued fraction */
    double b = x + 1.0 - s;
    double c = 1.0 / eps;
    double d = 1.0 / b;
    double h = d;

    for (int i = 1; i < MAX_ITER; i++) {
        double a = -i * (i - s);
        b += 2.0;
        d = a * d + b;
        if (fabs(d) < eps) d = eps;
        c = b + a / c;
        if (fabs(c) < eps) c = eps;
        d = 1.0 / d;
        double del = d * c;
        h *= del;

        if (fabs(del - 1.0) < eps) {
            break;
        }
    }

    return prefix * h;
}

double statscore_incomplete_gamma(double s, double x) {
    /* Input validation */
    if (s <= 0.0) {
        errno = EDOM;
        return NAN;
    }

    if (x < 0.0) {
        errno = EDOM;
        return NAN;
    }

    /* Boundary cases */
    if (x == 0.0) return 0.0;

    /* Choose method based on x vs s */
    if (x < s + 1.0) {
        /* Use series expansion */
        return incomplete_gamma_series(s, x);
    } else {
        /* Use continued fraction for upper, then compute lower */
        return 1.0 - incomplete_gamma_cf(s, x);
    }
}

float statscore_incomplete_gamma_f(float s, float x) {
    return (float)statscore_incomplete_gamma((double)s, (double)x);
}
