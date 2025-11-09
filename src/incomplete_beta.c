/**
 * @file incomplete_beta.c
 * @brief Implementation of incomplete beta function
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

/* Maximum number of iterations for continued fraction */
#define MAX_ITER 200

/**
 * @brief Power series expansion for incomplete beta
 *
 * Used when x < (a+1)/(a+b+2)
 */
static double incomplete_beta_series(double a, double b, double x) {
    double sum = 1.0;
    double term = 1.0;
    double a_orig = a;

    /* Compute x^a * (1-x)^b / (a * B(a,b)) efficiently */
    double prefix;
    if (a > 1.0 && b > 1.0) {
        double lnprefix = a * log(x) + b * log(1.0 - x) - statscore_lbeta(a, b) - log(a);
        prefix = exp(lnprefix);
    } else {
        prefix = pow(x, a) * pow(1.0 - x, b) / (a * statscore_beta(a, b));
    }

    /* Series: sum of x^k * (a+b-1)_k / ((a+1)_k * k!) */
    for (int n = 1; n < MAX_ITER; n++) {
        term *= (a + b - 1.0 + n - 1.0) / (a + n) * x;
        sum += term;

        if (fabs(term / sum) < DBL_EPSILON) {
            break;
        }
    }

    return prefix * sum;
}

/**
 * @brief Continued fraction expansion for incomplete beta
 *
 * Used when x >= (a+1)/(a+b+2)
 */
static double incomplete_beta_cf(double a, double b, double x) {
    const double eps = DBL_EPSILON;
    double qab = a + b;
    double qap = a + 1.0;
    double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;

    if (fabs(d) < eps) d = eps;
    d = 1.0 / d;
    double h = d;

    for (int m = 1; m < MAX_ITER; m++) {
        int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));

        /* Even step */
        d = 1.0 + aa * d;
        if (fabs(d) < eps) d = eps;
        c = 1.0 + aa / c;
        if (fabs(c) < eps) c = eps;
        d = 1.0 / d;
        h *= d * c;

        /* Odd step */
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (fabs(d) < eps) d = eps;
        c = 1.0 + aa / c;
        if (fabs(c) < eps) c = eps;
        d = 1.0 / d;
        double del = d * c;
        h *= del;

        if (fabs(del - 1.0) < eps) {
            break;
        }
    }

    /* Compute x^a * (1-x)^b / (a * B(a,b)) */
    double prefix;
    if (a > 1.0 && b > 1.0) {
        double lnprefix = a * log(x) + b * log(1.0 - x) - statscore_lbeta(a, b);
        prefix = exp(lnprefix);
    } else {
        prefix = pow(x, a) * pow(1.0 - x, b) / statscore_beta(a, b);
    }

    return prefix * h / a;
}

double statscore_incomplete_beta(double x, double a, double b) {
    /* Input validation */
    if (a <= 0.0 || b <= 0.0) {
        errno = EDOM;
        return NAN;
    }

    if (x < 0.0 || x > 1.0) {
        errno = EDOM;
        return NAN;
    }

    /* Boundary cases */
    if (x == 0.0) return 0.0;
    if (x == 1.0) return 1.0;

    /* Use symmetry relation if needed: I_x(a,b) = 1 - I_{1-x}(b,a) */
    int symmetric = 0;
    if (x > (a + 1.0) / (a + b + 2.0)) {
        /* Use symmetry to improve convergence */
        double temp = a;
        a = b;
        b = temp;
        x = 1.0 - x;
        symmetric = 1;
    }

    double result;
    if (x < 0.5) {
        result = incomplete_beta_series(a, b, x);
    } else {
        result = incomplete_beta_cf(a, b, x);
    }

    if (symmetric) {
        result = 1.0 - result;
    }

    /* Clamp to [0, 1] to handle numerical errors */
    if (result < 0.0) result = 0.0;
    if (result > 1.0) result = 1.0;

    return result;
}

float statscore_incomplete_beta_f(float x, float a, float b) {
    return (float)statscore_incomplete_beta((double)x, (double)a, (double)b);
}
