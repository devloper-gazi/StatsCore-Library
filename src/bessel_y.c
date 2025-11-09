/**
 * @file bessel_y.c
 * @brief Implementation of Bessel function of the second kind Y_ν(x)
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

#define MAX_ITER 200

/**
 * @brief Bessel Y using relation to J
 *
 * Y_ν(x) = [J_ν(x) * cos(νπ) - J_{-ν}(x)] / sin(νπ)
 */
static double bessel_y_relation(double nu, double x) {
    double j_nu = statscore_bessel_j(nu, x);
    double j_mnu = statscore_bessel_j(-nu, x);

    double sin_nup = sin(nu * M_PI);
    double cos_nup = cos(nu * M_PI);

    if (fabs(sin_nup) < 1e-10) {
        /* Integer order, need limit */
        errno = EDOM;
        return NAN;
    }

    return (j_nu * cos_nup - j_mnu) / sin_nup;
}

/**
 * @brief Series expansion for Y_ν for integer orders
 */
static double bessel_y_series_int(int n, double x) {
    if (n < 0) {
        /* Y_{-n}(x) = (-1)^n * Y_n(x) */
        double result = bessel_y_series_int(-n, x);
        return (n % 2 == 0) ? result : -result;
    }

    /* For Y_0 and Y_1, use special series */
    if (n == 0) {
        /* Y_0(x) = (2/π) * [ln(x/2) * J_0(x) + series] */
        double j0 = statscore_bessel_j(0.0, x);
        double log_term = log(x / 2.0) + STATSCORE_EULER_GAMMA;

        double x2 = x / 2.0;
        double x2sq = x2 * x2;

        /* Series part */
        double sum = 0.0;
        double term = 1.0;
        for (int k = 1; k < MAX_ITER; k++) {
            term *= -x2sq / (k * k);
            double psi = 0.0;
            for (int j = 1; j <= k; j++) {
                psi += 1.0 / j;
            }
            sum += term * psi;

            if (fabs(term) < DBL_EPSILON * fabs(sum)) {
                break;
            }
        }

        return (2.0 / M_PI) * (log_term * j0 + sum);
    }

    /* For other integers, use recurrence */
    double y0 = bessel_y_series_int(0, x);
    if (n == 1) {
        /* Y_1 using series or recurrence from Y_0 and J_1 */
        double j1 = statscore_bessel_j(1.0, x);
        double log_term = log(x / 2.0) + STATSCORE_EULER_GAMMA;

        double x2 = x / 2.0;
        double x2sq = x2 * x2;

        double sum = -1.0 / x2;
        double term = x2;
        for (int k = 1; k < MAX_ITER; k++) {
            double psi_k = 0.0, psi_km1 = 0.0;
            for (int j = 1; j <= k; j++) {
                psi_k += 1.0 / j;
            }
            for (int j = 1; j < k; j++) {
                psi_km1 += 1.0 / j;
            }

            term *= -x2sq / (k * (k + 1));
            sum += term * (psi_k + psi_km1);

            if (fabs(term) < DBL_EPSILON * fabs(sum)) {
                break;
            }
        }

        return (2.0 / M_PI) * (log_term * j1 + sum);
    }

    /* Forward recurrence: Y_{n+1} = (2n/x) * Y_n - Y_{n-1} */
    double y_prev = y0;
    double y_curr = bessel_y_series_int(1, x);

    for (int i = 1; i < n; i++) {
        double y_next = (2.0 * i / x) * y_curr - y_prev;
        y_prev = y_curr;
        y_curr = y_next;
    }

    return y_curr;
}

double statscore_bessel_y(double nu, double x) {
    /* Input validation */
    if (statscore_isnan(nu) || statscore_isnan(x)) {
        errno = EDOM;
        return NAN;
    }

    /* Y_ν is singular at x = 0 */
    if (x <= 0.0) {
        errno = EDOM;
        return -INFINITY;
    }

    /* Check for integer order */
    int n = (int)floor(nu + 0.5);
    if (fabs(nu - n) < 1e-10) {
        /* Integer order */
        return bessel_y_series_int(n, x);
    } else {
        /* Non-integer order */
        return bessel_y_relation(nu, x);
    }
}

float statscore_bessel_y_f(float nu, float x) {
    return (float)statscore_bessel_y((double)nu, (double)x);
}
