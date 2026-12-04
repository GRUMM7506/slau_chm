#include "gauss.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

double euclideanNorm(const Vector& vector) {
    double sum = 0.0;
    for (double value : vector) {
        sum += value * value;
    }
    return std::sqrt(sum);
}

double manhattanNorm(const Vector& vector) {
    double sum = 0.0;
    for (double value : vector) {
        sum += std::abs(value);
    }
    return sum;
}

double chebyshevNorm(const Vector& vector) {
    double maximum = 0.0;
    for (double value : vector) {
        maximum = std::max(maximum, std::abs(value));
    }
    return maximum;
}

Vector residual(const Matrix& A, const Vector& x, const Vector& b) {
    const std::size_t n = A.size();
    if (x.size() != n || b.size() != n) {
        throw std::invalid_argument("Matrix and vector dimensions must match");
    }

    Vector r(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            r[i] += A(i, j) * x[j];
        }
        r[i] -= b[i];
    }
    return r;
}
