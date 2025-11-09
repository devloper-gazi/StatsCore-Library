/**
 * @file statscore.h
 * @brief Main header for StatsCore statistical special functions library
 *
 * StatsCore provides production-grade implementations of nine statistical
 * special functions that are fundamental to statistical computing but are
 * absent from standard C/C++ mathematics libraries.
 *
 * Functions implemented:
 * - Incomplete beta function and its inverse (for t-tests, F-tests)
 * - Incomplete gamma function family (for chi-squared tests)
 * - Normal distribution CDF and quantile (for z-tests)
 * - Bessel functions of arbitrary order (for specialized applications)
 *
 * Features:
 * - Thread-safe, no global state
 * - Numerical accuracy within 1-2 ULP
 * - Both C and C++ interfaces
 * - Cross-platform (Linux, macOS, Windows)
 * - Minimal dependencies
 *
 * Example usage (C):
 * @code
 * #include <statscore/statscore.h>
 *
 * // Compute p-value for t-test
 * double t = 2.5;
 * double df = 20;
 * double p = 2.0 * statscore_incomplete_beta((df + t*t) / (df + t*t + df),
 *                                             df/2.0, 0.5);
 * @endcode
 *
 * Example usage (C++):
 * @code
 * #include <statscore/statscore.h>
 *
 * using namespace statscore;
 *
 * try {
 *     double x = normal_cdf_inv(0.975);  // 1.96 for 95% CI
 *     double p = normal_cdf(1.96);        // 0.975
 * } catch (const domain_error& e) {
 *     // Handle invalid input
 * }
 * @endcode
 *
 * @author StatsCore Contributors
 * @copyright MIT License
 * @version 1.0.0
 */

#ifndef STATSCORE_H
#define STATSCORE_H

#include "config.h"
#include "common.h"
#include "statscore_c.h"

#ifdef __cplusplus
#include "statscore_cxx.hpp"
#endif

#endif /* STATSCORE_H */
