# StatsCore

**Production-grade statistical special functions library for C/C++**

[![CI](https://github.com/devloper-gazi/StatsCore-Library/workflows/CI/badge.svg)](https://github.com/devloper-gazi/StatsCore-Library/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

StatsCore is a high-performance C/C++ library implementing nine critical statistical special functions that are fundamental to statistical computing but absent from standard mathematics libraries. This library eliminates the need for statisticians to abandon low-level languages or adopt heavy dependencies for basic statistical operations.

### Why StatsCore?

The standard C/C++ math libraries provide basic functions like `sin()`, `exp()`, and `log()`, but lack essential statistical distributions and special functions. Implementing a simple t-test or chi-squared test from scratch requires complex numerical algorithms that are error-prone and difficult to optimize. StatsCore fills this gap with production-ready implementations based on the proven Cephes Mathematical Library.

### Key Features

- **Complete Statistical Toolkit**: Nine essential functions for hypothesis testing, confidence intervals, and probability calculations
- **Numerical Accuracy**: 1-2 ULP (units in last place) precision for both 32-bit and 64-bit floating-point
- **Thread-Safe**: No global state, safe for parallel computing with OpenMP or async runtimes
- **Cross-Platform**: Linux, macOS, and Windows with GCC, Clang, and MSVC support
- **Dual API**: C interface with errno error handling and C++ interface with exception-based errors
- **Flexible Deployment**: Shared library, static library, or header-only builds
- **Zero Dependencies**: Only requires standard C99/C++11 and math library

## Functions Implemented

### Incomplete Beta Functions

```c
double statscore_incomplete_beta(double x, double a, double b);
double statscore_incomplete_beta_inv(double p, double a, double b);
```

Used for: Student's t-distribution, F-distribution, binomial confidence intervals

### Incomplete Gamma Functions

```c
double statscore_incomplete_gamma(double s, double x);
double statscore_incomplete_gamma_complement(double s, double x);
double statscore_incomplete_gamma_inv(double s, double p);
```

Used for: Chi-squared distribution, gamma distribution, Poisson distribution

### Normal Distribution

```c
double statscore_normal_cdf(double x);
double statscore_normal_cdf_inv(double p);
```

Used for: Z-tests, standard normal quantiles, confidence intervals

### Bessel Functions

```c
double statscore_bessel_j(double nu, double x);
double statscore_bessel_y(double nu, double x);
```

Used for: Advanced signal processing, physics simulations, specialized statistical models

## Quick Start

### Installation

#### Using CMake

```bash
git clone https://github.com/devloper-gazi/StatsCore-Library.git
cd StatsCore-Library
mkdir build && cd build
cmake ..
make
sudo make install
```

#### Using vcpkg

```bash
vcpkg install statscore
```

#### Using Conan

```bash
conan install statscore/1.0.0@
```

### Basic Usage (C)

```c
#include <statscore/statscore.h>
#include <stdio.h>

int main() {
    // Compute 95th percentile of standard normal
    double z = statscore_normal_cdf_inv(0.95);
    printf("95th percentile: %.4f\n", z);

    // Compute probability P(Z ≤ 1.96)
    double p = statscore_normal_cdf(1.96);
    printf("P(Z ≤ 1.96) = %.4f\n", p);

    return 0;
}
```

Compile with:
```bash
gcc myprogram.c -lstatscore -lm -o myprogram
```

### Basic Usage (C++)

```cpp
#include <statscore/statscore.h>
#include <iostream>

int main() {
    using namespace statscore;

    try {
        double z = normal_cdf_inv(0.975);
        std::cout << "z-critical: " << z << std::endl;
    } catch (const domain_error& e) {
        std::cerr << "Error: " << e.what() << std::endl;
    }

    return 0;
}
```

## Examples

See the `examples/` directory for complete examples including:
- `ttest_example.c` - Student's t-test with confidence intervals
- `chisquared_example.c` - Chi-squared goodness-of-fit tests
- `confidence_interval_example.c` - Binomial proportion confidence intervals
- `cpp_example.cpp` - C++ API with exception handling

## Building from Source

### Requirements

- CMake 3.14 or later
- C99-compliant C compiler (GCC, Clang, or MSVC)
- C++11-compliant C++ compiler (for C++ API and tests)

### Build Options

```bash
cmake -B build \
  -DSTATSCORE_BUILD_SHARED=ON \
  -DSTATSCORE_BUILD_STATIC=ON \
  -DSTATSCORE_BUILD_TESTS=ON \
  -DSTATSCORE_BUILD_EXAMPLES=ON

cmake --build build
```

### Running Tests

```bash
cd build
ctest --output-on-failure
```

## API Reference

### Error Handling

**C API**: Functions return `NaN` on error and set `errno` to:
- `EDOM` - Domain error (invalid input parameters)
- `ERANGE` - Range error (overflow/underflow)

**C++ API**: Functions throw exceptions:
- `statscore::domain_error` - Invalid input parameters
- `statscore::runtime_error` - Computational failures

### Thread Safety

All functions are thread-safe. They use only local variables and function parameters with no global state or mutable shared data.

### Accuracy

All functions achieve 1-2 ULP (units in last place) accuracy for both float and double precision.

Validated against SciPy, Boost.Math, and published mathematical tables.

## License

MIT License - see [LICENSE](LICENSE) for details.

This library incorporates algorithms from the Cephes Mathematical Library by Stephen L. Moshier.

## Acknowledgments

- Algorithms based on the Cephes Mathematical Library by Stephen L. Moshier
- Numerical methods from Abramowitz & Stegun
- Validated against SciPy and Boost.Math reference implementations

---

**StatsCore** - Bringing statistical computing to C/C++ without the complexity
