/**
 * @file statscore_c.h
 * @brief C API for StatsCore statistical special functions
 *
 * This header provides C-style functions for statistical special functions.
 * All functions use errno for error reporting and return NaN on error.
 */

#ifndef STATSCORE_C_H
#define STATSCORE_C_H

#include "config.h"
#include "common.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Regularized incomplete beta function I_x(a,b)
 *
 * Computes the regularized incomplete beta function:
 * I_x(a,b) = B_x(a,b) / B(a,b) = (1/B(a,b)) * ∫[0,x] t^(a-1) * (1-t)^(b-1) dt
 *
 * This function is fundamental for computing probabilities and quantiles
 * for the beta, binomial, and F distributions.
 *
 * @param x Integration upper limit, must be in [0, 1]
 * @param a Shape parameter, must be > 0
 * @param b Shape parameter, must be > 0
 * @return Value of I_x(a,b) in [0, 1], or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP for both float and double precision
 * @note Thread-safe: yes
 * @note Complexity: O(max(a,b)) worst case
 */
STATSCORE_API double statscore_incomplete_beta(double x, double a, double b);
STATSCORE_API float statscore_incomplete_beta_f(float x, float a, float b);

/**
 * @brief Inverse incomplete beta function (quantile function)
 *
 * Solves I_x(a,b) = p for x, where I_x is the regularized incomplete beta.
 * This is the quantile function for the beta distribution and is used
 * to compute quantiles for Student's t and F distributions.
 *
 * @param p Probability value, must be in [0, 1]
 * @param a Shape parameter, must be > 0
 * @param b Shape parameter, must be > 0
 * @return Value x such that I_x(a,b) = p, or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Complexity: O(log(1/ε) * max(a,b)) where ε is target precision
 */
STATSCORE_API double statscore_incomplete_beta_inv(double p, double a, double b);
STATSCORE_API float statscore_incomplete_beta_inv_f(float p, float a, float b);

/**
 * @brief Regularized incomplete gamma function P(s,x)
 *
 * Computes the regularized lower incomplete gamma function:
 * P(s,x) = γ(s,x) / Γ(s) = (1/Γ(s)) * ∫[0,x] t^(s-1) * e^(-t) dt
 *
 * This is the CDF of the gamma distribution and is used for chi-squared tests.
 *
 * @param s Shape parameter, must be > 0
 * @param x Integration upper limit, must be >= 0
 * @return Value of P(s,x) in [0, 1], or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Satisfies: P(s,x) + Q(s,x) = 1 within machine precision
 */
STATSCORE_API double statscore_incomplete_gamma(double s, double x);
STATSCORE_API float statscore_incomplete_gamma_f(float s, float x);

/**
 * @brief Complementary regularized incomplete gamma function Q(s,x)
 *
 * Computes the regularized upper incomplete gamma function:
 * Q(s,x) = Γ(s,x) / Γ(s) = (1/Γ(s)) * ∫[x,∞] t^(s-1) * e^(-t) dt = 1 - P(s,x)
 *
 * Uses direct computation rather than 1 - P(s,x) to avoid cancellation
 * when P(s,x) is close to 1.
 *
 * @param s Shape parameter, must be > 0
 * @param x Integration lower limit, must be >= 0
 * @return Value of Q(s,x) in [0, 1], or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Satisfies: P(s,x) + Q(s,x) = 1 within machine precision
 */
STATSCORE_API double statscore_incomplete_gamma_complement(double s, double x);
STATSCORE_API float statscore_incomplete_gamma_complement_f(float s, float x);

/**
 * @brief Inverse incomplete gamma function (quantile function)
 *
 * Solves P(s,x) = p for x, where P is the regularized incomplete gamma.
 * This is the quantile function for the gamma and chi-squared distributions.
 *
 * @param s Shape parameter, must be > 0
 * @param p Probability value, must be in [0, 1]
 * @return Value x such that P(s,x) = p, or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Complexity: O(log(1/ε) * s) where ε is target precision
 */
STATSCORE_API double statscore_incomplete_gamma_inv(double s, double p);
STATSCORE_API float statscore_incomplete_gamma_inv_f(float s, float p);

/**
 * @brief Bessel function of the first kind J_ν(x)
 *
 * Computes the Bessel function of the first kind of arbitrary real order ν.
 * Uses series expansion for small x, asymptotic expansion for large x,
 * and recurrence relations for intermediate x.
 *
 * @param nu Order (can be any real number, including negative and non-integer)
 * @param x Argument, can be any real number
 * @return Value of J_ν(x), or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note For half-integer orders, reduces to elementary functions
 */
STATSCORE_API double statscore_bessel_j(double nu, double x);
STATSCORE_API float statscore_bessel_j_f(float nu, float x);

/**
 * @brief Bessel function of the second kind Y_ν(x)
 *
 * Computes the Bessel function of the second kind (Neumann function)
 * of arbitrary real order ν. Singular at x = 0.
 *
 * @param nu Order (can be any real number)
 * @param x Argument, must be > 0
 * @return Value of Y_ν(x), or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Singular at x = 0: returns -∞
 */
STATSCORE_API double statscore_bessel_y(double nu, double x);
STATSCORE_API float statscore_bessel_y_f(float nu, float x);

/**
 * @brief Standard normal cumulative distribution function Φ(x)
 *
 * Computes the CDF of the standard normal distribution:
 * Φ(x) = (1/√(2π)) * ∫[-∞,x] e^(-t²/2) dt
 *
 * This is more convenient than erf() for statistical applications.
 *
 * @param x Value at which to evaluate the CDF
 * @return Probability Φ(x) in [0, 1], or NaN on error (sets errno)
 *
 * @note Accuracy: within 1 ULP
 * @note Thread-safe: yes
 * @note Optimized for the range [0.01, 0.99] typical in statistical tests
 */
STATSCORE_API double statscore_normal_cdf(double x);
STATSCORE_API float statscore_normal_cdf_f(float x);

/**
 * @brief Inverse standard normal CDF (quantile function, probit)
 *
 * Solves Φ(x) = p for x, where Φ is the standard normal CDF.
 * Also known as the probit function or normal quantile function.
 *
 * @param p Probability, must be in (0, 1)
 * @return Value x such that Φ(x) = p, or NaN on error (sets errno)
 *
 * @note Accuracy: within 1-2 ULP
 * @note Thread-safe: yes
 * @note Uses Beasley-Springer-Moro algorithm with Halley refinement
 */
STATSCORE_API double statscore_normal_cdf_inv(double p);
STATSCORE_API float statscore_normal_cdf_inv_f(float p);

#ifdef __cplusplus
}
#endif

#endif /* STATSCORE_C_H */
