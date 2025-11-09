/**
 * @file test_bessel.c
 * @brief Tests for Bessel functions
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <math.h>

#define TOLERANCE 1e-8
#define TEST_TOLERANCE(expected, actual, tol) \
    (fabs((expected) - (actual)) < (tol))

static int test_count = 0;
static int fail_count = 0;

static void test_case(const char *name, double expected, double actual, double tol) {
    test_count++;
    if (TEST_TOLERANCE(expected, actual, tol)) {
        printf("  PASS: %s\n", name);
    } else {
        printf("  FAIL: %s (expected %.10f, got %.10f, diff %.10e)\n",
               name, expected, actual, fabs(expected - actual));
        fail_count++;
    }
}

int test_bessel(void) {
    printf("\n--- Bessel J Function Tests ---\n");

    /* J_0(0) = 1 */
    test_case("J_0(0) = 1", 1.0,
              statscore_bessel_j(0.0, 0.0), TOLERANCE);

    /* J_n(0) = 0 for n > 0 */
    test_case("J_1(0) = 0", 0.0,
              statscore_bessel_j(1.0, 0.0), TOLERANCE);

    test_case("J_2(0) = 0", 0.0,
              statscore_bessel_j(2.0, 0.0), TOLERANCE);

    /* Known values for J_0 */
    test_case("J_0(1) ≈ 0.7652", 0.7651976866,
              statscore_bessel_j(0.0, 1.0), 1e-6);

    test_case("J_0(2) ≈ 0.2239", 0.2238907791,
              statscore_bessel_j(0.0, 2.0), 1e-6);

    /* Known values for J_1 */
    test_case("J_1(1) ≈ 0.4401", 0.4400505857,
              statscore_bessel_j(1.0, 1.0), 1e-6);

    test_case("J_1(2) ≈ 0.5767", 0.5767248078,
              statscore_bessel_j(1.0, 2.0), 1e-6);

    /* J_2 values */
    test_case("J_2(2) ≈ 0.3528", 0.3528340286,
              statscore_bessel_j(2.0, 2.0), 1e-6);

    /* Half-integer orders (should reduce to elementary functions) */
    /* J_{1/2}(x) = sqrt(2/(πx)) * sin(x) */
    double x = 2.0;
    double expected = sqrt(2.0 / (M_PI * x)) * sin(x);
    test_case("J_{1/2}(2) elementary", expected,
              statscore_bessel_j(0.5, x), 1e-6);

    /* Bessel Y Function Tests */
    printf("\n--- Bessel Y Function Tests ---\n");

    /* Y_0(1) */
    test_case("Y_0(1) ≈ 0.0883", 0.0883239,
              statscore_bessel_y(0.0, 1.0), 1e-4);

    /* Y_1(1) */
    test_case("Y_1(1) ≈ -0.7812", -0.7812128,
              statscore_bessel_y(1.0, 1.0), 1e-4);

    /* Y_0(2) */
    test_case("Y_0(2) ≈ 0.5104", 0.5104,
              statscore_bessel_y(0.0, 2.0), 1e-3);

    printf("\nBessel functions: %d/%d tests passed\n",
           test_count - fail_count, test_count);

    return fail_count;
}
