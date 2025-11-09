/**
 * @file confidence_interval_example.c
 * @brief Example: Confidence intervals using StatsCore
 *
 * Demonstrates binomial proportion confidence intervals using
 * the incomplete beta function (Clopper-Pearson method).
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <math.h>

/**
 * @brief Clopper-Pearson exact confidence interval for binomial proportion
 */
void binomial_ci(int successes, int trials, double confidence,
                 double *lower, double *upper) {
    double alpha = 1.0 - confidence;

    if (successes == 0) {
        *lower = 0.0;
        *upper = 1.0 - pow(alpha / 2.0, 1.0 / trials);
    } else if (successes == trials) {
        *lower = pow(alpha / 2.0, 1.0 / trials);
        *upper = 1.0;
    } else {
        /* Lower bound: solve incomplete_beta(p, successes, trials - successes + 1) = 1 - alpha/2 */
        *lower = statscore_incomplete_beta_inv(alpha / 2.0,
                                                (double)successes,
                                                (double)(trials - successes + 1));

        /* Upper bound: solve incomplete_beta(p, successes + 1, trials - successes) = alpha/2 */
        *upper = statscore_incomplete_beta_inv(1.0 - alpha / 2.0,
                                                (double)(successes + 1),
                                                (double)(trials - successes));
    }
}

/**
 * @brief Normal approximation confidence interval
 */
void normal_approx_ci(int successes, int trials, double confidence,
                      double *lower, double *upper) {
    double p = (double)successes / trials;
    double se = sqrt(p * (1.0 - p) / trials);

    double z = statscore_normal_cdf_inv((1.0 + confidence) / 2.0);
    double margin = z * se;

    *lower = p - margin;
    *upper = p + margin;

    /* Clamp to [0, 1] */
    if (*lower < 0.0) *lower = 0.0;
    if (*upper > 1.0) *upper = 1.0;
}

int main(void) {
    printf("Binomial Proportion Confidence Intervals\n");
    printf("=========================================\n\n");

    /* Example 1: Clinical trial */
    printf("Example 1: Clinical Trial Success Rate\n");
    printf("---------------------------------------\n");
    int successes = 45;
    int trials = 100;
    double confidence = 0.95;

    printf("Successes: %d\n", successes);
    printf("Trials: %d\n", trials);
    printf("Sample proportion: %.3f\n", (double)successes / trials);
    printf("Confidence level: %.1f%%\n\n", confidence * 100);

    /* Clopper-Pearson exact CI */
    double lower_exact, upper_exact;
    binomial_ci(successes, trials, confidence, &lower_exact, &upper_exact);

    printf("Clopper-Pearson exact %g%% CI: [%.4f, %.4f]\n",
           confidence * 100, lower_exact, upper_exact);

    /* Normal approximation */
    double lower_normal, upper_normal;
    normal_approx_ci(successes, trials, confidence, &lower_normal, &upper_normal);

    printf("Normal approximation %g%% CI: [%.4f, %.4f]\n\n",
           confidence * 100, lower_normal, upper_normal);

    /* Example 2: Small sample */
    printf("Example 2: Small Sample (Exact vs Approximate)\n");
    printf("----------------------------------------------\n");
    successes = 3;
    trials = 10;

    printf("Successes: %d\n", successes);
    printf("Trials: %d\n", trials);
    printf("Sample proportion: %.3f\n", (double)successes / trials);
    printf("Confidence level: %.1f%%\n\n", confidence * 100);

    binomial_ci(successes, trials, confidence, &lower_exact, &upper_exact);
    normal_approx_ci(successes, trials, confidence, &lower_normal, &upper_normal);

    printf("Clopper-Pearson exact %g%% CI: [%.4f, %.4f]\n",
           confidence * 100, lower_exact, upper_exact);
    printf("Normal approximation %g%% CI: [%.4f, %.4f]\n",
           confidence * 100, lower_normal, upper_normal);
    printf("\nNote: Normal approximation is less accurate for small samples.\n\n");

    /* Example 3: Multiple confidence levels */
    printf("Example 3: Different Confidence Levels\n");
    printf("--------------------------------------\n");
    successes = 72;
    trials = 200;

    printf("Successes: %d\n", successes);
    printf("Trials: %d\n", trials);
    printf("Sample proportion: %.3f\n\n", (double)successes / trials);

    double levels[] = {0.90, 0.95, 0.99};
    int n_levels = sizeof(levels) / sizeof(levels[0]);

    printf("Confidence Level     Lower      Upper     Width\n");
    printf("----------------   --------   --------   -------\n");

    for (int i = 0; i < n_levels; i++) {
        double lower, upper;
        binomial_ci(successes, trials, levels[i], &lower, &upper);
        printf("     %.0f%%          %.4f     %.4f     %.4f\n",
               levels[i] * 100, lower, upper, upper - lower);
    }

    printf("\nNote: Higher confidence → wider interval\n\n");

    /* Example 4: Edge cases */
    printf("Example 4: Edge Cases\n");
    printf("---------------------\n");

    /* All successes */
    successes = 20;
    trials = 20;
    binomial_ci(successes, trials, 0.95, &lower_exact, &upper_exact);
    printf("All successes (%d/%d): 95%% CI = [%.4f, %.4f]\n",
           successes, trials, lower_exact, upper_exact);

    /* No successes */
    successes = 0;
    trials = 20;
    binomial_ci(successes, trials, 0.95, &lower_exact, &upper_exact);
    printf("No successes (%d/%d):  95%% CI = [%.4f, %.4f]\n",
           successes, trials, lower_exact, upper_exact);

    return 0;
}
