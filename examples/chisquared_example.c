/**
 * @file chisquared_example.c
 * @brief Example: Chi-squared goodness-of-fit test using StatsCore
 *
 * This example demonstrates how to perform a chi-squared test
 * using the incomplete gamma function.
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <math.h>

/**
 * @brief Compute chi-squared statistic
 */
double compute_chisq_statistic(const double *observed, const double *expected, int n) {
    double chisq = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = observed[i] - expected[i];
        chisq += (diff * diff) / expected[i];
    }
    return chisq;
}

/**
 * @brief Compute p-value from chi-squared statistic
 */
double chisq_pvalue(double chisq, int df) {
    /* P(χ² > chisq) = Q(df/2, chisq/2) = 1 - P(df/2, chisq/2) */
    return statscore_incomplete_gamma_complement(df / 2.0, chisq / 2.0);
}

int main(void) {
    printf("Chi-Squared Goodness-of-Fit Test Example\n");
    printf("=========================================\n\n");

    /* Example: Testing if a die is fair */
    printf("Testing if a six-sided die is fair:\n");
    printf("Rolled 600 times\n\n");

    double observed[] = {95, 103, 98, 104, 97, 103};
    double expected[] = {100, 100, 100, 100, 100, 100};
    int categories = 6;

    printf("Face  Observed  Expected\n");
    printf("----  --------  --------\n");
    for (int i = 0; i < categories; i++) {
        printf("  %d     %3.0f       %3.0f\n", i + 1, observed[i], expected[i]);
    }
    printf("\n");

    /* Compute chi-squared statistic */
    double chisq = compute_chisq_statistic(observed, expected, categories);
    int df = categories - 1;

    /* Compute p-value */
    double p = chisq_pvalue(chisq, df);

    printf("Results:\n");
    printf("--------\n");
    printf("χ² statistic: %.4f\n", chisq);
    printf("degrees of freedom: %d\n", df);
    printf("p-value: %.6f\n", p);

    if (p < 0.05) {
        printf("\nConclusion: Reject null hypothesis at α=0.05\n");
        printf("The die appears to be biased.\n");
    } else {
        printf("\nConclusion: Fail to reject null hypothesis at α=0.05\n");
        printf("The die appears to be fair.\n");
    }

    /* Compute critical value */
    double alpha = 0.05;
    double critical = statscore_incomplete_gamma_inv(df / 2.0, 1.0 - alpha) * 2.0;
    printf("\nCritical value at α=%.2f: %.4f\n", alpha, critical);

    if (chisq > critical) {
        printf("χ² (%.4f) > critical (%.4f): Reject H₀\n", chisq, critical);
    } else {
        printf("χ² (%.4f) ≤ critical (%.4f): Fail to reject H₀\n", chisq, critical);
    }

    printf("\n--- Another Example: Independence Test ---\n\n");

    /* 2x3 contingency table */
    printf("Testing independence of two categorical variables:\n");
    printf("Contingency table (Treatment x Outcome):\n\n");

    double table[2][3] = {
        {15, 25, 10},  /* Treatment A */
        {20, 15, 15}   /* Treatment B */
    };

    int rows = 2, cols = 3;

    printf("            Outcome 1  Outcome 2  Outcome 3  Total\n");
    for (int i = 0; i < rows; i++) {
        printf("Treatment %c    %2.0f         %2.0f         %2.0f       %2.0f\n",
               'A' + i, table[i][0], table[i][1], table[i][2],
               table[i][0] + table[i][1] + table[i][2]);
    }

    /* Compute row and column totals */
    double row_totals[2] = {0}, col_totals[3] = {0};
    double grand_total = 0.0;

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            row_totals[i] += table[i][j];
            col_totals[j] += table[i][j];
            grand_total += table[i][j];
        }
    }

    /* Compute expected values and chi-squared */
    chisq = 0.0;
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            double exp_val = (row_totals[i] * col_totals[j]) / grand_total;
            double diff = table[i][j] - exp_val;
            chisq += (diff * diff) / exp_val;
        }
    }

    df = (rows - 1) * (cols - 1);
    p = chisq_pvalue(chisq, df);

    printf("\nResults:\n");
    printf("--------\n");
    printf("χ² statistic: %.4f\n", chisq);
    printf("degrees of freedom: %d\n", df);
    printf("p-value: %.6f\n", p);

    if (p < 0.05) {
        printf("\nConclusion: Reject null hypothesis at α=0.05\n");
        printf("Treatment and outcome are not independent.\n");
    } else {
        printf("\nConclusion: Fail to reject null hypothesis at α=0.05\n");
        printf("No evidence against independence.\n");
    }

    return 0;
}
