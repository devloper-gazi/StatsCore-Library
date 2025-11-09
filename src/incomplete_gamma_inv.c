/**
 * @file incomplete_gamma_inv.c
 * @brief Implementation of inverse incomplete gamma function
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

#define MAX_ITER 100

/**
 * @brief Initial approximation using Wilson-Hilferty transformation
 */
static double incomplete_gamma_inv_initial(double s, double p) {
    if (p >= 1.0) {
        return DBL_MAX;
    }
    if (p <= 0.0) {
        return 0.0;
    }

    /* For small s, use simple approximation */
    if (s == 1.0) {
        return -log(1.0 - p);
    }

    /* Wilson-Hilferty approximation: χ²/ν ≈ (1 - 2/(9ν) + z*sqrt(2/(9ν)))³ */
    double z;
    if (p < 0.5) {
        /* Approximate normal quantile for p */
        double t = sqrt(-2.0 * log(p));
        z = -(t - (2.30753 + 0.27061 * t) / (1.0 + 0.99229 * t + 0.04481 * t * t));
    } else if (p > 0.5) {
        double t = sqrt(-2.0 * log(1.0 - p));
        z = (t - (2.30753 + 0.27061 * t) / (1.0 + 0.99229 * t + 0.04481 * t * t));
    } else {
        z = 0.0;
    }

    double y = s * pow(1.0 - 1.0 / (9.0 * s) + z / (3.0 * sqrt(s)), 3.0);

    if (y <= 0.0) {
        y = 0.001;
    }

    return y;
}

/**
 * @brief Derivative of incomplete gamma (PDF of gamma distribution)
 */
static double incomplete_gamma_derivative(double s, double x) {
    if (x <= 0.0) {
        if (s == 1.0) return 1.0;
        return 0.0;
    }

    /* d/dx P(s,x) = x^(s-1) * e^(-x) / Γ(s) */
    double lnpdf = (s - 1.0) * log(x) - x - statscore_lgamma(s);
    return exp(lnpdf);
}

double statscore_incomplete_gamma_inv(double s, double p) {
    /* Input validation */
    if (s <= 0.0) {
        errno = EDOM;
        return NAN;
    }

    if (p < 0.0 || p > 1.0) {
        errno = EDOM;
        return NAN;
    }

    /* Boundary cases */
    if (p == 0.0) return 0.0;
    if (p == 1.0) return INFINITY;

    /* Use complement if p > 0.5 for better accuracy */
    int use_complement = 0;
    if (p > 0.5) {
        p = 1.0 - p;
        use_complement = 1;
    }

    /* Get initial approximation */
    double x = incomplete_gamma_inv_initial(s, p);

    /* Newton-Raphson iteration */
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double fx;
        if (use_complement) {
            fx = statscore_incomplete_gamma_complement(s, x) - p;
        } else {
            fx = statscore_incomplete_gamma(s, x) - p;
        }

        if (fabs(fx) < DBL_EPSILON * 100.0) {
            break;
        }

        double fpx = incomplete_gamma_derivative(s, x);
        if (use_complement) {
            fpx = -fpx;
        }

        if (fpx == 0.0) {
            break;
        }

        /* Newton step */
        double dx = fx / fpx;

        /* Halley correction for faster convergence */
        double fppx = fpx * ((s - 1.0) / x - 1.0);
        double halley = dx * fppx / (2.0 * fpx);

        if (fabs(halley) < 1.0) {
            dx = dx / (1.0 - halley);
        }

        /* Update with damping to ensure x > 0 */
        double x_new = x - dx;

        if (x_new <= 0.0) {
            x_new = x / 2.0;
        }

        /* Check for convergence */
        if (fabs(x_new - x) < DBL_EPSILON * x) {
            x = x_new;
            break;
        }

        x = x_new;
    }

    /* Ensure x > 0 */
    if (x < 0.0) x = 0.0;

    return x;
}

float statscore_incomplete_gamma_inv_f(float s, float p) {
    return (float)statscore_incomplete_gamma_inv((double)s, (double)p);
}
