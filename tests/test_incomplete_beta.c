/**
 * @file test_incomplete_beta.c
 * @brief Tests for incomplete beta functions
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

int test_incomplete_beta(void) {
    printf("\n--- Incomplete Beta Function Tests ---\n");

    /* Boundary tests */
    test_case("I(0, 1, 1) = 0", 0.0,
              statscore_incomplete_beta(0.0, 1.0, 1.0), TOLERANCE);

    test_case("I(1, 1, 1) = 1", 1.0,
              statscore_incomplete_beta(1.0, 1.0, 1.0), TOLERANCE);

    /* Uniform distribution: I(x, 1, 1) = x */
    test_case("I(0.5, 1, 1) = 0.5", 0.5,
              statscore_incomplete_beta(0.5, 1.0, 1.0), TOLERANCE);

    /* Symmetric beta: I(0.5, a, a) = 0.5 */
    test_case("I(0.5, 2, 2) = 0.5", 0.5,
              statscore_incomplete_beta(0.5, 2.0, 2.0), TOLERANCE);

    test_case("I(0.5, 5, 5) = 0.5", 0.5,
              statscore_incomplete_beta(0.5, 5.0, 5.0), TOLERANCE);

    /* Known values */
    test_case("I(0.3, 2, 3)", 0.47178,
              statscore_incomplete_beta(0.3, 2.0, 3.0), 1e-5);

    test_case("I(0.7, 3, 2)", 0.91630,
              statscore_incomplete_beta(0.7, 3.0, 2.0), 1e-5);

    /* Symmetry relation: I(x, a, b) + I(1-x, b, a) = 1 */
    double x = 0.4, a = 2.5, b = 3.7;
    double i1 = statscore_incomplete_beta(x, a, b);
    double i2 = statscore_incomplete_beta(1.0 - x, b, a);
    test_case("Symmetry I(x,a,b) + I(1-x,b,a) = 1", 1.0, i1 + i2, 1e-12);

    /* Inverse function tests */
    printf("\n--- Incomplete Beta Inverse Tests ---\n");

    /* Round-trip tests */
    double p = 0.5;
    a = 2.0; b = 3.0;
    x = statscore_incomplete_beta_inv(p, a, b);
    double p_back = statscore_incomplete_beta(x, a, b);
    test_case("inv(I) round-trip for p=0.5, a=2, b=3", p, p_back, TOLERANCE);

    p = 0.975;
    a = 0.5; b = 10.0;
    x = statscore_incomplete_beta_inv(p, a, b);
    p_back = statscore_incomplete_beta(x, a, b);
    test_case("inv(I) round-trip for p=0.975, a=0.5, b=10", p, p_back, 1e-8);

    /* Boundary tests for inverse */
    test_case("inv(0, 1, 1) = 0", 0.0,
              statscore_incomplete_beta_inv(0.0, 1.0, 1.0), TOLERANCE);

    test_case("inv(1, 1, 1) = 1", 1.0,
              statscore_incomplete_beta_inv(1.0, 1.0, 1.0), TOLERANCE);

    printf("\nIncomplete beta: %d/%d tests passed\n",
           test_count - fail_count, test_count);

    return fail_count;
}
