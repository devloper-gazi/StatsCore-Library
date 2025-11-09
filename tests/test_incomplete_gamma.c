/**
 * @file test_incomplete_gamma.c
 * @brief Tests for incomplete gamma functions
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

int test_incomplete_gamma(void) {
    printf("\n--- Incomplete Gamma Function Tests ---\n");

    /* Boundary tests */
    test_case("P(1, 0) = 0", 0.0,
              statscore_incomplete_gamma(1.0, 0.0), TOLERANCE);

    /* Exponential distribution: P(1, x) = 1 - e^(-x) */
    test_case("P(1, 1) = 1 - e^(-1)", 1.0 - exp(-1.0),
              statscore_incomplete_gamma(1.0, 1.0), TOLERANCE);

    test_case("P(1, 2) = 1 - e^(-2)", 1.0 - exp(-2.0),
              statscore_incomplete_gamma(1.0, 2.0), TOLERANCE);

    /* Known values */
    test_case("P(2, 1)", 0.26424,
              statscore_incomplete_gamma(2.0, 1.0), 1e-5);

    test_case("P(5, 3)", 0.18473,
              statscore_incomplete_gamma(5.0, 3.0), 1e-5);

    /* Complement tests */
    printf("\n--- Incomplete Gamma Complement Tests ---\n");

    /* P(s,x) + Q(s,x) = 1 */
    double s = 3.5, x = 2.7;
    double p = statscore_incomplete_gamma(s, x);
    double q = statscore_incomplete_gamma_complement(s, x);
    test_case("P(s,x) + Q(s,x) = 1", 1.0, p + q, 1e-12);

    /* Q(1, 0) = 1 */
    test_case("Q(1, 0) = 1", 1.0,
              statscore_incomplete_gamma_complement(1.0, 0.0), TOLERANCE);

    /* Q(1, x) = e^(-x) */
    test_case("Q(1, 1) = e^(-1)", exp(-1.0),
              statscore_incomplete_gamma_complement(1.0, 1.0), TOLERANCE);

    /* Inverse function tests */
    printf("\n--- Incomplete Gamma Inverse Tests ---\n");

    /* Round-trip tests */
    double p_in = 0.5;
    s = 2.0;
    x = statscore_incomplete_gamma_inv(s, p_in);
    double p_out = statscore_incomplete_gamma(s, x);
    test_case("inv(P) round-trip for p=0.5, s=2", p_in, p_out, 1e-8);

    p_in = 0.95;
    s = 5.0;
    x = statscore_incomplete_gamma_inv(s, p_in);
    p_out = statscore_incomplete_gamma(s, x);
    test_case("inv(P) round-trip for p=0.95, s=5", p_in, p_out, 1e-8);

    /* Boundary tests */
    test_case("inv(s, 0) = 0", 0.0,
              statscore_incomplete_gamma_inv(1.0, 0.0), TOLERANCE);

    printf("\nIncomplete gamma: %d/%d tests passed\n",
           test_count - fail_count, test_count);

    return fail_count;
}
