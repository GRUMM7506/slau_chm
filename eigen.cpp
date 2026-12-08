#include "eigen.h"

#include <algorithm>
#include <cmath>
#include <random>

using namespace std;

namespace {

// Случайный стартовый вектор почти наверняка не ортогонален
// собственному вектору искомого собственного числа.
Vector startVector(size_t n) {
    mt19937 generator(12345);
    uniform_real_distribution<double> distribution(0.5, 1.5);

    Vector v(n);
    for (double& value : v) {
        value = distribution(generator);
    }
    return v;
}

void normalize(Vector& v) {
    const double norm = euclideanNorm(v);
    for (double& value : v) {
        value /= norm;
    }
}

double dot(const Vector& a, const Vector& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}

}  // namespace

PowerMethodResult powerMethod(const Matrix& A, double eps, int maxIter) {
    PowerMethodResult result;
    const size_t n = A.size();
    if (n == 0) {
        return result;
    }

    Vector v = startVector(n);
    normalize(v);

    for (int k = 1; k <= maxIter; ++k) {
        Vector Av = multiply(A, v);
        const double lambda = dot(Av, v);  // отношение Рэлея, ‖v‖ = 1

        double discrepancy = 0.0;  // ‖A·v − λ·v‖
        for (size_t i = 0; i < n; ++i) {
            const double d = Av[i] - lambda * v[i];
            discrepancy += d * d;
        }
        discrepancy = sqrt(discrepancy);

        result.eigenvalue = lambda;
        result.iterations = k;

        if (discrepancy <= eps * abs(lambda)) {
            result.converged = true;
            break;
        }

        const double norm = euclideanNorm(Av);
        if (norm == 0.0) {  // A·v = 0: собственное число 0
            result.converged = true;
            break;
        }
        for (size_t i = 0; i < n; ++i) {
            v[i] = Av[i] / norm;
        }
    }
    return result;
}

EigenBounds estimateEigenBounds(const Matrix& A, double eps, int maxIter) {
    const size_t n = A.size();
    EigenBounds bounds;

    const PowerMethodResult largest = powerMethod(A, eps, maxIter);
    bounds.max = largest.eigenvalue;

    // B = λ_max·I − A
    Matrix B(n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            B(i, j) = -A(i, j);
        }
        B(i, i) += bounds.max;
    }

    const PowerMethodResult shifted = powerMethod(B, eps, maxIter);
    bounds.min = bounds.max - shifted.eigenvalue;
    bounds.converged = largest.converged && shifted.converged;
    return bounds;
}

EigenBounds gershgorinBounds(const Matrix& A) {
    const size_t n = A.size();
    EigenBounds bounds;
    if (n == 0) {
        return bounds;
    }

    bounds.min = A(0, 0);
    bounds.max = A(0, 0);
    for (size_t i = 0; i < n; ++i) {
        double radius = 0.0;
        for (size_t j = 0; j < n; ++j) {
            if (j != i) {
                radius += abs(A(i, j));
            }
        }
        if (i == 0) {
            bounds.min = A(i, i) - radius;
            bounds.max = A(i, i) + radius;
        } else {
            bounds.min = min(bounds.min, A(i, i) - radius);
            bounds.max = max(bounds.max, A(i, i) + radius);
        }
    }
    bounds.converged = true;
    return bounds;
}
