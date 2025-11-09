/**
 * @file test_normal.c
 * @brief Tests for normal distribution functions
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <math.h>

#define TOLERANCE 1e-10
#define TEST_TOLERANCE(expected, actual, tol) \
    (fabs((expected) - (actual)) < (tol))

static int test_count = 0;
static int fail_count = 0;

static void test_case(const char *name, double expected, double actual, double tol) {
    test_count++;
    if (TEST_TOLERANCE(expected, actual, tol)) {
        printf("  PASS: %s\n", name);
    } else {
        printf("  FAIL: %s (expected %.15f, got %.15f, diff %.15e)\n",
               name, expected, actual, fabs(expected - actual));
        fail_count++;
    }
}

int test_normal(void) {
    printf("\n--- Normal CDF Tests ---\n");

    /* Known values */
    test_case("Φ(0) = 0.5", 0.5,
              statscore_normal_cdf(0.0), TOLERANCE);

    test_case("Φ(-∞) = 0", 0.0,
              statscore_normal_cdf(-100.0), 1e-15);

    test_case("Φ(+∞) = 1", 1.0,
              statscore_normal_cdf(100.0), 1e-15);

    /* Symmetry: Φ(-x) = 1 - Φ(x) */
    double x = 1.5;
    double p1 = statscore_normal_cdf(x);
    double p2 = statscore_normal_cdf(-x);
    test_case("Φ(-x) + Φ(x) = 1", 1.0, p1 + p2, 1e-12);

    /* Standard values */
    test_case("Φ(1.96) ≈ 0.975", 0.9750021048517796,
              statscore_normal_cdf(1.96), 1e-10);

    test_case("Φ(-1.96) ≈ 0.025", 0.0249978951482204,
              statscore_normal_cdf(-1.96), 1e-10);

    test_case("Φ(1) ≈ 0.8413", 0.8413447460685429,
              statscore_normal_cdf(1.0), 1e-10);

    test_case("Φ(2) ≈ 0.9772", 0.9772498680518208,
              statscore_normal_cdf(2.0), 1e-10);

    test_case("Φ(3) ≈ 0.9987", 0.9986501019683699,
              statscore_normal_cdf(3.0), 1e-10);

    /* Inverse CDF tests */
    printf("\n--- Normal CDF Inverse Tests ---\n");

    /* Known values */
    test_case("Φ^(-1)(0.5) = 0", 0.0,
              statscore_normal_cdf_inv(0.5), TOLERANCE);

    test_case("Φ^(-1)(0.975) ≈ 1.96", 1.96,
              statscore_normal_cdf_inv(0.975), 1e-6);

    test_case("Φ^(-1)(0.025) ≈ -1.96", -1.96,
              statscore_normal_cdf_inv(0.025), 1e-6);

    /* Round-trip tests */
    double p = 0.9;
    x = statscore_normal_cdf_inv(p);
    double p_back = statscore_normal_cdf(x);
    test_case("inv(Φ) round-trip for p=0.9", p, p_back, 1e-12);

    p = 0.1;
    x = statscore_normal_cdf_inv(p);
    p_back = statscore_normal_cdf(x);
    test_case("inv(Φ) round-trip for p=0.1", p, p_back, 1e-12);

    p = 0.01;
    x = statscore_normal_cdf_inv(p);
    p_back = statscore_normal_cdf(x);
    test_case("inv(Φ) round-trip for p=0.01", p, p_back, 1e-10);

    p = 0.99;
    x = statscore_normal_cdf_inv(p);
    p_back = statscore_normal_cdf(x);
    test_case("inv(Φ) round-trip for p=0.99", p, p_back, 1e-10);

    /* Symmetry: Φ^(-1)(1-p) = -Φ^(-1)(p) */
    p = 0.3;
    double x1 = statscore_normal_cdf_inv(p);
    double x2 = statscore_normal_cdf_inv(1.0 - p);
    test_case("Φ^(-1)(1-p) = -Φ^(-1)(p)", -x1, x2, 1e-10);

    printf("\nNormal distribution: %d/%d tests passed\n",
           test_count - fail_count, test_count);

    return fail_count;
}
