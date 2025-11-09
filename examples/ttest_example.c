/**
 * @file ttest_example.c
 * @brief Example: Student's t-test using StatsCore
 *
 * This example demonstrates how to perform a two-sample t-test
 * using the incomplete beta function.
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <math.h>

/**
 * @brief Compute two-sample t-statistic
 */
double compute_t_statistic(const double *x1, int n1,
                           const double *x2, int n2,
                           double *df_out) {
    /* Compute means */
    double mean1 = 0.0, mean2 = 0.0;
    for (int i = 0; i < n1; i++) mean1 += x1[i];
    for (int i = 0; i < n2; i++) mean2 += x2[i];
    mean1 /= n1;
    mean2 /= n2;

    /* Compute variances */
    double var1 = 0.0, var2 = 0.0;
    for (int i = 0; i < n1; i++) {
        double diff = x1[i] - mean1;
        var1 += diff * diff;
    }
    for (int i = 0; i < n2; i++) {
        double diff = x2[i] - mean2;
        var2 += diff * diff;
    }
    var1 /= (n1 - 1);
    var2 /= (n2 - 1);

    /* Pooled standard error */
    double se = sqrt(var1 / n1 + var2 / n2);

    /* Degrees of freedom (Welch-Satterthwaite) */
    double df = pow(var1 / n1 + var2 / n2, 2.0) /
                (pow(var1 / n1, 2.0) / (n1 - 1) + pow(var2 / n2, 2.0) / (n2 - 1));

    *df_out = df;

    /* t-statistic */
    return (mean1 - mean2) / se;
}

/**
 * @brief Compute two-tailed p-value from t and df
 */
double t_test_pvalue(double t, double df) {
    /* Use incomplete beta to compute p-value */
    /* P(|T| > |t|) = I_{df/(df+t²)}(df/2, 1/2) */

    double x = df / (df + t * t);
    double p = statscore_incomplete_beta(x, df / 2.0, 0.5);

    return p;
}

int main(void) {
    printf("Two-Sample t-Test Example\n");
    printf("=========================\n\n");

    /* Sample data: treatment vs control */
    double treatment[] = {23.5, 24.1, 23.8, 24.5, 23.9, 24.2, 23.7, 24.0};
    double control[] = {22.1, 21.8, 22.3, 21.9, 22.5, 22.0, 21.7};

    int n_treatment = sizeof(treatment) / sizeof(treatment[0]);
    int n_control = sizeof(control) / sizeof(control[0]);

    printf("Treatment group (n=%d): ", n_treatment);
    for (int i = 0; i < n_treatment; i++) {
        printf("%.1f ", treatment[i]);
    }
    printf("\n");

    printf("Control group (n=%d): ", n_control);
    for (int i = 0; i < n_control; i++) {
        printf("%.1f ", control[i]);
    }
    printf("\n\n");

    /* Perform t-test */
    double df;
    double t = compute_t_statistic(treatment, n_treatment,
                                   control, n_control, &df);

    double p = t_test_pvalue(t, df);

    printf("Results:\n");
    printf("--------\n");
    printf("t-statistic: %.4f\n", t);
    printf("degrees of freedom: %.2f\n", df);
    printf("two-tailed p-value: %.6f\n", p);

    if (p < 0.05) {
        printf("\nConclusion: Reject null hypothesis at α=0.05\n");
        printf("The difference is statistically significant.\n");
    } else {
        printf("\nConclusion: Fail to reject null hypothesis at α=0.05\n");
        printf("The difference is not statistically significant.\n");
    }

    /* Compute 95% confidence interval for difference */
    double t_crit = statscore_normal_cdf_inv(0.975) * sqrt(2.0); /* Approximation */
    /* For exact: use inverse incomplete beta */
    double alpha = 0.05;
    double x = statscore_incomplete_beta_inv(1.0 - alpha / 2.0, df / 2.0, 0.5);
    t_crit = sqrt(df * (1.0 / x - 1.0));

    /* Recompute for CI */
    double mean1 = 0.0, mean2 = 0.0;
    for (int i = 0; i < n_treatment; i++) mean1 += treatment[i];
    for (int i = 0; i < n_control; i++) mean2 += control[i];
    mean1 /= n_treatment;
    mean2 /= n_control;

    double var1 = 0.0, var2 = 0.0;
    for (int i = 0; i < n_treatment; i++) {
        double diff = treatment[i] - mean1;
        var1 += diff * diff;
    }
    for (int i = 0; i < n_control; i++) {
        double diff = control[i] - mean2;
        var2 += diff * diff;
    }
    var1 /= (n_treatment - 1);
    var2 /= (n_control - 1);

    double se = sqrt(var1 / n_treatment + var2 / n_control);
    double diff = mean1 - mean2;
    double margin = t_crit * se;

    printf("\n95%% Confidence Interval for difference: [%.3f, %.3f]\n",
           diff - margin, diff + margin);

    return 0;
}
