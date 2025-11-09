/**
 * @file common.c
 * @brief Common utility functions for StatsCore
 */

#include "statscore/common.h"
#include <math.h>
#include <float.h>

/* Use standard library functions if available */
#ifdef __STDC_VERSION__
#if __STDC_VERSION__ >= 199901L
#define HAS_C99_MATH
#endif
#endif

double statscore_log1p(double x) {
#ifdef HAS_C99_MATH
    return log1p(x);
#else
    if (fabs(x) > 0.375) {
        return log(1.0 + x);
    }
    /* Use Taylor series for small x to avoid cancellation */
    double sum = 0.0;
    double term = x;
    double xpow = x;
    for (int i = 1; i <= 20; i++) {
        sum += term / i;
        xpow *= -x;
        term = xpow;
        if (fabs(term / sum) < DBL_EPSILON) break;
    }
    return sum;
#endif
}

double statscore_expm1(double x) {
#ifdef HAS_C99_MATH
    return expm1(x);
#else
    if (fabs(x) > 0.01) {
        return exp(x) - 1.0;
    }
    /* Use Taylor series for small x */
    double sum = 0.0;
    double term = x;
    double factorial = 1.0;
    for (int i = 1; i <= 20; i++) {
        sum += term;
        factorial *= (i + 1);
        term *= x;
        term /= (i + 1);
        if (fabs(term) < DBL_EPSILON * fabs(sum)) break;
    }
    return sum;
#endif
}

double statscore_lgamma(double x) {
    /* Use standard lgamma if available */
#ifdef HAS_C99_MATH
    return lgamma(x);
#else
    /* Lanczos approximation coefficients (g=7) */
    static const double coef[9] = {
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7
    };

    if (x < 0.5) {
        /* Reflection formula: Γ(1-x)Γ(x) = π/sin(πx) */
        return log(M_PI / sin(M_PI * x)) - statscore_lgamma(1.0 - x);
    }

    x -= 1.0;
    double a = coef[0];
    for (int i = 1; i < 9; i++) {
        a += coef[i] / (x + i);
    }

    double t = x + 7.5;
    return 0.5 * log(2.0 * M_PI) + (x + 0.5) * log(t) - t + log(a);
#endif
}

double statscore_beta(double a, double b) {
    return exp(statscore_lbeta(a, b));
}

double statscore_lbeta(double a, double b) {
    return statscore_lgamma(a) + statscore_lgamma(b) - statscore_lgamma(a + b);
}

double statscore_polyeval(const double *coef, int n, double x) {
    if (n <= 0) return 0.0;

    /* Horner's method */
    double result = coef[n - 1];
    for (int i = n - 2; i >= 0; i--) {
        result = result * x + coef[i];
    }
    return result;
}

double statscore_rateval(const double *num, int nnum,
                          const double *den, int nden, double x) {
    double p = statscore_polyeval(num, nnum, x);
    double q = statscore_polyeval(den, nden, x);

    if (q == 0.0) {
        errno = ERANGE;
        return NAN;
    }

    return p / q;
}
