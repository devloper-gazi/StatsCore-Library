/**
 * @file statscore_cxx.hpp
 * @brief C++ API for StatsCore statistical special functions
 *
 * This header provides C++ wrappers with exception-based error handling.
 * All functions throw statscore::domain_error or statscore::runtime_error
 * on invalid inputs or computational failures.
 */

#ifndef STATSCORE_CXX_HPP
#define STATSCORE_CXX_HPP

#include "statscore_c.h"
#include <stdexcept>
#include <string>
#include <cmath>

namespace statscore {

/**
 * @brief Exception thrown for domain errors (invalid input parameters)
 */
class domain_error : public std::domain_error {
public:
    explicit domain_error(const std::string& what_arg)
        : std::domain_error(what_arg) {}
};

/**
 * @brief Exception thrown for runtime errors (convergence failures, etc.)
 */
class runtime_error : public std::runtime_error {
public:
    explicit runtime_error(const std::string& what_arg)
        : std::runtime_error(what_arg) {}
};

namespace detail {
    inline void check_result(double result, const char* function_name) {
        if (std::isnan(result)) {
            if (errno == EDOM) {
                throw domain_error(std::string(function_name) + ": domain error");
            } else if (errno == ERANGE) {
                throw runtime_error(std::string(function_name) + ": range error");
            } else {
                throw runtime_error(std::string(function_name) + ": computational error");
            }
        }
    }
}

/**
 * @brief Regularized incomplete beta function I_x(a,b)
 *
 * @throws domain_error if x not in [0,1] or a,b <= 0
 * @throws runtime_error if computation fails
 */
inline double incomplete_beta(double x, double a, double b) {
    errno = 0;
    double result = statscore_incomplete_beta(x, a, b);
    detail::check_result(result, "incomplete_beta");
    return result;
}

inline float incomplete_beta(float x, float a, float b) {
    errno = 0;
    float result = statscore_incomplete_beta_f(x, a, b);
    detail::check_result(result, "incomplete_beta");
    return result;
}

/**
 * @brief Inverse incomplete beta function (quantile function)
 *
 * @throws domain_error if p not in [0,1] or a,b <= 0
 * @throws runtime_error if convergence fails
 */
inline double incomplete_beta_inv(double p, double a, double b) {
    errno = 0;
    double result = statscore_incomplete_beta_inv(p, a, b);
    detail::check_result(result, "incomplete_beta_inv");
    return result;
}

inline float incomplete_beta_inv(float p, float a, float b) {
    errno = 0;
    float result = statscore_incomplete_beta_inv_f(p, a, b);
    detail::check_result(result, "incomplete_beta_inv");
    return result;
}

/**
 * @brief Regularized incomplete gamma function P(s,x)
 *
 * @throws domain_error if s <= 0 or x < 0
 * @throws runtime_error if computation fails
 */
inline double incomplete_gamma(double s, double x) {
    errno = 0;
    double result = statscore_incomplete_gamma(s, x);
    detail::check_result(result, "incomplete_gamma");
    return result;
}

inline float incomplete_gamma(float s, float x) {
    errno = 0;
    float result = statscore_incomplete_gamma_f(s, x);
    detail::check_result(result, "incomplete_gamma");
    return result;
}

/**
 * @brief Complementary regularized incomplete gamma function Q(s,x)
 *
 * @throws domain_error if s <= 0 or x < 0
 * @throws runtime_error if computation fails
 */
inline double incomplete_gamma_complement(double s, double x) {
    errno = 0;
    double result = statscore_incomplete_gamma_complement(s, x);
    detail::check_result(result, "incomplete_gamma_complement");
    return result;
}

inline float incomplete_gamma_complement(float s, float x) {
    errno = 0;
    float result = statscore_incomplete_gamma_complement_f(s, x);
    detail::check_result(result, "incomplete_gamma_complement");
    return result;
}

/**
 * @brief Inverse incomplete gamma function (quantile function)
 *
 * @throws domain_error if s <= 0 or p not in [0,1]
 * @throws runtime_error if convergence fails
 */
inline double incomplete_gamma_inv(double s, double p) {
    errno = 0;
    double result = statscore_incomplete_gamma_inv(s, p);
    detail::check_result(result, "incomplete_gamma_inv");
    return result;
}

inline float incomplete_gamma_inv(float s, float p) {
    errno = 0;
    float result = statscore_incomplete_gamma_inv_f(s, p);
    detail::check_result(result, "incomplete_gamma_inv");
    return result;
}

/**
 * @brief Bessel function of the first kind J_ν(x)
 *
 * @throws runtime_error if computation fails
 */
inline double bessel_j(double nu, double x) {
    errno = 0;
    double result = statscore_bessel_j(nu, x);
    detail::check_result(result, "bessel_j");
    return result;
}

inline float bessel_j(float nu, float x) {
    errno = 0;
    float result = statscore_bessel_j_f(nu, x);
    detail::check_result(result, "bessel_j");
    return result;
}

/**
 * @brief Bessel function of the second kind Y_ν(x)
 *
 * @throws domain_error if x <= 0
 * @throws runtime_error if computation fails
 */
inline double bessel_y(double nu, double x) {
    errno = 0;
    double result = statscore_bessel_y(nu, x);
    detail::check_result(result, "bessel_y");
    return result;
}

inline float bessel_y(float nu, float x) {
    errno = 0;
    float result = statscore_bessel_y_f(nu, x);
    detail::check_result(result, "bessel_y");
    return result;
}

/**
 * @brief Standard normal cumulative distribution function Φ(x)
 */
inline double normal_cdf(double x) {
    errno = 0;
    double result = statscore_normal_cdf(x);
    detail::check_result(result, "normal_cdf");
    return result;
}

inline float normal_cdf(float x) {
    errno = 0;
    float result = statscore_normal_cdf_f(x);
    detail::check_result(result, "normal_cdf");
    return result;
}

/**
 * @brief Inverse standard normal CDF (quantile function, probit)
 *
 * @throws domain_error if p not in (0,1)
 * @throws runtime_error if computation fails
 */
inline double normal_cdf_inv(double p) {
    errno = 0;
    double result = statscore_normal_cdf_inv(p);
    detail::check_result(result, "normal_cdf_inv");
    return result;
}

inline float normal_cdf_inv(float p) {
    errno = 0;
    float result = statscore_normal_cdf_inv_f(p);
    detail::check_result(result, "normal_cdf_inv");
    return result;
}

} // namespace statscore

#endif /* STATSCORE_CXX_HPP */
