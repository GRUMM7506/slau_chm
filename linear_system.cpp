#include "linear_system.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace std;

double euclideanNorm(const Vector& vec) {
    double sum = 0.0;
    for (double value : vec) {
        sum += value * value;
    }
    return sqrt(sum);
}

double manhattanNorm(const Vector& vec) {
    double sum = 0.0;
    for (double value : vec) {
        sum += abs(value);
    }
    return sum;
}

double chebyshevNorm(const Vector& vec) {
    double maximum = 0.0;
    for (double value : vec) {
        maximum = max(maximum, abs(value));
    }
    return maximum;
}

Vector residual(const Matrix& A, const Vector& x, const Vector& b) {
    const size_t n = A.size();
    if (x.size() != n || b.size() != n) {
        throw invalid_argument("Matrix and vector dimensions must match");
    }

    Vector r(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            r[i] += A(i, j) * x[j];
        }
        r[i] -= b[i];
    }
    return r;
}

Vector multiply(const Matrix& A, const Vector& x) {
    const size_t n = A.size();
    if (x.size() != n) {
        throw invalid_argument("Matrix and vector dimensions must match");
    }

    Vector result(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            result[i] += A(i, j) * x[j];
        }
    }
    return result;
}

double averageError(const Vector& r) {
    if (r.empty()) {
        return 0.0;
    }
    return manhattanNorm(r) / static_cast<double>(r.size());
}

Vector errorVector(const Vector& exact, const Vector& computed) {
    if (exact.size() != computed.size()) {
        throw invalid_argument("Vector dimensions must match");
    }

    Vector e(exact.size());
    for (size_t i = 0; i < exact.size(); ++i) {
        e[i] = exact[i] - computed[i];
    }
    return e;
}
