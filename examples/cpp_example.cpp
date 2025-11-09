/**
 * @file cpp_example.cpp
 * @brief C++ API example with exception handling
 */

#include <statscore/statscore.h>
#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>

using namespace statscore;

/**
 * @brief Compute sample statistics
 */
struct SampleStats {
    double mean;
    double variance;
    int n;
};

SampleStats compute_stats(const std::vector<double>& data) {
    SampleStats stats;
    stats.n = data.size();

    stats.mean = 0.0;
    for (double x : data) {
        stats.mean += x;
    }
    stats.mean /= stats.n;

    stats.variance = 0.0;
    for (double x : data) {
        double diff = x - stats.mean;
        stats.variance += diff * diff;
    }
    stats.variance /= (stats.n - 1);

    return stats;
}

/**
 * @brief Perform one-sample t-test
 */
void one_sample_ttest(const std::vector<double>& data, double mu0, double alpha = 0.05) {
    try {
        auto stats = compute_stats(data);

        // Compute t-statistic
        double se = std::sqrt(stats.variance / stats.n);
        double t = (stats.mean - mu0) / se;
        double df = stats.n - 1;

        // Compute p-value
        double x = df / (df + t * t);
        double p = incomplete_beta(x, df / 2.0, 0.5);

        std::cout << std::fixed << std::setprecision(4);
        std::cout << "\nOne-Sample t-Test\n";
        std::cout << "=================\n";
        std::cout << "Sample size: " << stats.n << "\n";
        std::cout << "Sample mean: " << stats.mean << "\n";
        std::cout << "Sample std dev: " << std::sqrt(stats.variance) << "\n";
        std::cout << "Null hypothesis: μ = " << mu0 << "\n";
        std::cout << "t-statistic: " << t << "\n";
        std::cout << "df: " << df << "\n";
        std::cout << "p-value: " << p << "\n";

        if (p < alpha) {
            std::cout << "Reject H₀ at α=" << alpha << "\n";
        } else {
            std::cout << "Fail to reject H₀ at α=" << alpha << "\n";
        }

        // Confidence interval
        double t_crit_val = incomplete_beta_inv(1.0 - alpha / 2.0, df / 2.0, 0.5);
        double t_crit = std::sqrt(df * (1.0 / t_crit_val - 1.0));
        double margin = t_crit * se;

        std::cout << std::setprecision(3);
        std::cout << (1.0 - alpha) * 100 << "% CI: ["
                  << stats.mean - margin << ", "
                  << stats.mean + margin << "]\n";

    } catch (const domain_error& e) {
        std::cerr << "Domain error: " << e.what() << "\n";
    } catch (const runtime_error& e) {
        std::cerr << "Runtime error: " << e.what() << "\n";
    }
}

/**
 * @brief Demonstrate normal distribution functions
 */
void demonstrate_normal() {
    std::cout << "\nNormal Distribution Functions\n";
    std::cout << "==============================\n";

    try {
        // Common z-scores and their probabilities
        std::vector<double> z_scores = {-3.0, -2.0, -1.96, -1.0, 0.0, 1.0, 1.96, 2.0, 3.0};

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "\n  z-score     Φ(z)      \n";
        std::cout << "----------  ----------\n";

        for (double z : z_scores) {
            double p = normal_cdf(z);
            std::cout << std::setw(8) << z << "    " << p << "\n";
        }

        // Quantiles
        std::cout << "\nCommon Quantiles\n";
        std::cout << "----------------\n";
        std::vector<double> probabilities = {0.01, 0.025, 0.05, 0.5, 0.95, 0.975, 0.99};

        std::cout << "Probability    Quantile\n";
        std::cout << "-----------  -----------\n";

        for (double p : probabilities) {
            double q = normal_cdf_inv(p);
            std::cout << std::setw(8) << p << "     "
                      << std::setw(8) << q << "\n";
        }

        // Test invalid input
        std::cout << "\nTesting error handling...\n";
        try {
            double invalid = normal_cdf_inv(1.5);  // Should throw
            std::cout << "ERROR: Should have thrown exception!\n";
        } catch (const domain_error& e) {
            std::cout << "Correctly caught domain_error for p=1.5\n";
        }

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
    }
}

/**
 * @brief Demonstrate incomplete gamma functions
 */
void demonstrate_gamma() {
    std::cout << "\nIncomplete Gamma Functions (Chi-squared)\n";
    std::cout << "=========================================\n";

    try {
        std::cout << std::fixed << std::setprecision(4);

        // Chi-squared critical values
        std::vector<int> dfs = {1, 2, 5, 10, 20};
        double alpha = 0.05;

        std::cout << "\nChi-squared critical values (α=" << alpha << ")\n";
        std::cout << "  df     Critical Value\n";
        std::cout << "----   ----------------\n";

        for (int df : dfs) {
            double critical = incomplete_gamma_inv(df / 2.0, 1.0 - alpha) * 2.0;
            std::cout << std::setw(4) << df << "        " << critical << "\n";
        }

        // P-values
        std::cout << "\nChi-squared p-values\n";
        std::cout << "χ² = 10.0 with varying df:\n";
        std::cout << "  df     p-value\n";
        std::cout << "----   ---------\n";

        double chisq = 10.0;
        for (int df : dfs) {
            double p = incomplete_gamma_complement(df / 2.0, chisq / 2.0);
            std::cout << std::setw(4) << df << "    " << p << "\n";
        }

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
    }
}

int main() {
    std::cout << "StatsCore C++ API Examples\n";
    std::cout << "==========================\n";

    // Example data
    std::vector<double> sample_data = {
        12.3, 11.8, 13.1, 12.6, 11.9, 12.8, 13.0, 12.4, 11.7, 12.9
    };

    // Perform t-test
    one_sample_ttest(sample_data, 12.0);

    // Normal distribution demo
    demonstrate_normal();

    // Gamma distribution demo
    demonstrate_gamma();

    std::cout << "\nAll examples completed successfully!\n";

    return 0;
}
