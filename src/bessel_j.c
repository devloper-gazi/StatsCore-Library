/**
 * @file bessel_j.c
 * @brief Implementation of Bessel function of the first kind J_ν(x)
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

#define MAX_ITER 200

/**
 * @brief Series expansion for small arguments
 */
static double bessel_j_series(double nu, double x) {
    double x2 = x / 2.0;
    double term = pow(x2, nu) / exp(statscore_lgamma(nu + 1.0));
    double sum = term;
    double x2sq = x2 * x2;

    for (int k = 1; k < MAX_ITER; k++) {
        term *= -x2sq / (k * (nu + k));
        sum += term;

        if (fabs(term / sum) < DBL_EPSILON) {
            break;
        }
    }

    return sum;
}

/**
 * @brief Asymptotic expansion for large arguments
 */
static double bessel_j_asymptotic(double nu, double x) {
    /* J_ν(x) ≈ sqrt(2/(πx)) * [P(ν,x)*cos(χ) - Q(ν,x)*sin(χ)] */
    /* where χ = x - (ν/2 + 1/4)π */

    double chi = x - (nu / 2.0 + 0.25) * M_PI;

    /* Simplified asymptotic: just leading term */
    double amp = sqrt(2.0 / (M_PI * x));

    return amp * cos(chi);
}

/**
 * @brief Recurrence relation for Bessel functions
 *
 * J_{ν-1}(x) + J_{ν+1}(x) = (2ν/x) * J_ν(x)
 */
static double bessel_j_recurrence(double nu, double x) {
    /* Use Miller's algorithm (backward recurrence) for integer orders */
    int n = (int)floor(nu + 0.5);

    if (fabs(nu - n) > 0.01) {
        /* Non-integer order, use forward recurrence from series */
        return bessel_j_series(nu, x);
    }

    /* For integer orders, use backward recurrence */
    if (n < 0) {
        /* J_{-n}(x) = (-1)^n * J_n(x) */
        double result = bessel_j_recurrence(-nu, x);
        return (n % 2 == 0) ? result : -result;
    }

    if (n == 0) {
        /* J_0(x) using series */
        return bessel_j_series(0.0, x);
    }

    if (n == 1) {
        return bessel_j_series(1.0, x);
    }

    /* Backward recurrence for stability */
    int m = n + (int)sqrt(40.0 * n);
    double j_m = 0.0;
    double j_mp1 = 1.0;
    double j_n = 0.0;

    for (int i = m; i >= 1; i--) {
        double j_im1 = (2.0 * i / x) * j_m - j_mp1;
        j_mp1 = j_m;
        j_m = j_im1;

        if (i == n) {
            j_n = j_m;
        }
    }

    /* Normalize using J_0 */
    double j_0 = j_m;
    double j_0_true = bessel_j_series(0.0, x);
    double scale = j_0_true / j_0;

    return j_n * scale;
}

double statscore_bessel_j(double nu, double x) {
    /* Handle special cases */
    if (statscore_isnan(nu) || statscore_isnan(x)) {
        errno = EDOM;
        return NAN;
    }

    /* Handle x = 0 */
    if (x == 0.0) {
        if (nu == 0.0) {
            return 1.0;
        } else if (nu > 0.0) {
            return 0.0;
        } else {
            errno = EDOM;
            return NAN;
        }
    }

    /* Handle negative x: J_ν(-x) = (-1)^ν * J_ν(x) for integer ν */
    if (x < 0.0) {
        int n = (int)floor(nu + 0.5);
        if (fabs(nu - n) < 1e-10) {
            double result = statscore_bessel_j(nu, -x);
            return (n % 2 == 0) ? result : -result;
        } else {
            /* For non-integer orders, result is complex */
            errno = EDOM;
            return NAN;
        }
    }

    /* Choose method based on x and nu */
    if (x < 10.0) {
        /* Use series for small arguments */
        return bessel_j_series(nu, x);
    } else if (x > 50.0) {
        /* Use asymptotic expansion for large arguments */
        return bessel_j_asymptotic(nu, x);
    } else {
        /* Use recurrence for intermediate arguments */
        return bessel_j_recurrence(nu, x);
    }
}

float statscore_bessel_j_f(float nu, float x) {
    return (float)statscore_bessel_j((double)nu, (double)x);
}
