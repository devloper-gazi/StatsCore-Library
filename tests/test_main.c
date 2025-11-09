/**
 * @file test_main.c
 * @brief Main test driver for StatsCore
 */

#include <stdio.h>
#include <string.h>

/* Forward declarations */
int test_incomplete_beta(void);
int test_incomplete_gamma(void);
int test_normal(void);
int test_bessel(void);

int main(int argc, char *argv[]) {
    const char *test_name = (argc > 1) ? argv[1] : "all";

    int failures = 0;

    printf("StatsCore Test Suite\n");
    printf("====================\n\n");

    if (strcmp(test_name, "all") == 0 || strcmp(test_name, "beta") == 0) {
        printf("Running incomplete beta tests...\n");
        failures += test_incomplete_beta();
    }

    if (strcmp(test_name, "all") == 0 || strcmp(test_name, "gamma") == 0) {
        printf("Running incomplete gamma tests...\n");
        failures += test_incomplete_gamma();
    }

    if (strcmp(test_name, "all") == 0 || strcmp(test_name, "normal") == 0) {
        printf("Running normal distribution tests...\n");
        failures += test_normal();
    }

    if (strcmp(test_name, "all") == 0 || strcmp(test_name, "bessel") == 0) {
        printf("Running Bessel function tests...\n");
        failures += test_bessel();
    }

    printf("\n====================\n");
    if (failures == 0) {
        printf("All tests passed!\n");
        return 0;
    } else {
        printf("%d test(s) failed.\n", failures);
        return 1;
    }
}
