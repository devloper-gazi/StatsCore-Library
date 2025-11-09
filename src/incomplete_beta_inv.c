/**
 * @file incomplete_beta_inv.c
 * @brief Implementation of inverse incomplete beta function
 *
 * Based on algorithms from Cephes Mathematical Library
 */

#include "statscore/statscore_c.h"
#include <math.h>
#include <float.h>

#define MAX_ITER 100

/**
 * @brief Initial approximation for inverse incomplete beta
 */
static double incomplete_beta_inv_initial(double p, double a, double b) {
    double y;

    /* Use different approximations based on parameters */
    if (a == 1.0 && b == 1.0) {
        /* Uniform distribution */
        return p;
    }

    if (a == 0.5 && b == 0.5) {
        /* Arcsine distribution */
        y = sin(M_PI * p / 2.0);
        return y * y;
    }

    if (b == 1.0) {
        /* Power distribution */
        return pow(p, 1.0 / a);
    }

    if (a == 1.0) {
        /* Power distribution (reversed) */
        return 1.0 - pow(1.0 - p, 1.0 / b);
    }

    /* Use Wilson-Hilferty approximation for general case */
    double lna = log(a / (a + b));
    double lnb = log(b / (a + b));

    double t = p;
    if (p < 0.5) {
        y = a;
    } else {
        y = b;
        t = 1.0 - p;
    }

    /* Crude approximation based on normal */
    double z;
    if (t < 1e-8) {
        z = -8.0;
    } else if (t > 1.0 - 1e-8) {
        z = 8.0;
    } else {
        /* Simple approximation for normal quantile */
        if (t == 0.5) {
            z = 0.0;
        } else if (t < 0.5) {
            double r = sqrt(-2.0 * log(t));
            z = -(r - (2.30753 + 0.27061 * r) / (1.0 + 0.99229 * r + 0.04481 * r * r));
        } else {
            double r = sqrt(-2.0 * log(1.0 - t));
            z = (r - (2.30753 + 0.27061 * r) / (1.0 + 0.99229 * r + 0.04481 * r * r));
        }
    }

    double r = (z * z - 3.0) / 6.0;
    double s = 1.0 / (2.0 * y - 1.0);
    double w = z * sqrt(r + s) / s - (1.0 / (2.0 * b - 1.0) - 1.0 / (2.0 * a - 1.0)) *
                                        (r + 5.0 / 6.0 - 2.0 / (3.0 * s));
    double x0 = a / (a + b * exp(2.0 * w));

    /* Ensure x0 is in (0, 1) */
    if (x0 < 0.0) x0 = 0.001;
    if (x0 > 1.0) x0 = 0.999;

    if (p < 0.5) {
        return x0;
    } else {
        return 1.0 - x0;
    }
}

/**
 * @brief Derivative of incomplete beta (PDF of beta distribution)
 */
static double incomplete_beta_derivative(double x, double a, double b) {
    if (x <= 0.0 || x >= 1.0) {
        return 0.0;
    }

    /* d/dx I_x(a,b) = x^(a-1) * (1-x)^(b-1) / B(a,b) */
    double lnpdf = (a - 1.0) * log(x) + (b - 1.0) * log(1.0 - x) - statscore_lbeta(a, b);
    return exp(lnpdf);
}

double statscore_incomplete_beta_inv(double p, double a, double b) {
    /* Input validation */
    if (a <= 0.0 || b <= 0.0) {
        errno = EDOM;
        return NAN;
    }

    if (p < 0.0 || p > 1.0) {
        errno = EDOM;
        return NAN;
    }

    /* Boundary cases */
    if (p == 0.0) return 0.0;
    if (p == 1.0) return 1.0;

    /* Use symmetry if p > 0.5 */
    int symmetric = 0;
    if (p > 0.5) {
        double temp = a;
        a = b;
        b = temp;
        p = 1.0 - p;
        symmetric = 1;
    }

    /* Get initial approximation */
    double x = incomplete_beta_inv_initial(p, a, b);

    /* Newton-Raphson iteration with Halley correction */
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double fx = statscore_incomplete_beta(x, a, b);
        double error = fx - p;

        if (fabs(error) < DBL_EPSILON * 10.0) {
            break;
        }

        double fpx = incomplete_beta_derivative(x, a, b);

        if (fpx == 0.0) {
            /* Derivative is zero, can't continue */
            break;
        }

        /* Newton step */
        double dx = error / fpx;

        /* Halley correction for faster convergence */
        double fppx = fpx * ((a - 1.0) / x - (b - 1.0) / (1.0 - x));
        double halley = dx * fppx / (2.0 * fpx);

        if (fabs(halley) < 1.0) {
            dx = dx / (1.0 - halley);
        }

        /* Update with damping to ensure x stays in (0, 1) */
        double x_new = x - dx;

        /* Ensure we stay in bounds */
        if (x_new <= 0.0) {
            x_new = x / 2.0;
        } else if (x_new >= 1.0) {
            x_new = (x + 1.0) / 2.0;
        }

        /* Check for convergence */
        if (fabs(x_new - x) < DBL_EPSILON * x) {
            x = x_new;
            break;
        }

        x = x_new;
    }

    /* Apply symmetry if needed */
    if (symmetric) {
        x = 1.0 - x;
    }

    /* Clamp to [0, 1] */
    if (x < 0.0) x = 0.0;
    if (x > 1.0) x = 1.0;

    return x;
}

float statscore_incomplete_beta_inv_f(float p, float a, float b) {
    return (float)statscore_incomplete_beta_inv((double)p, (double)a, (double)b);
}
