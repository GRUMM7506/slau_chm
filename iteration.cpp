#include "iteration.h"

#include <cmath>

using namespace std;

namespace {

// Во сколько раз невязка должна вырасти, чтобы считать процесс расходящимся.
const double kDivergenceFactor = 1e10;

}  // namespace

IterationResult simpleIteration(const Matrix& A, const Vector& b, double tau,
                                double eps, int maxIter) {
    const size_t n = A.size();
    IterationResult result;
    result.tau = tau;
    result.x = Vector(n, 0.0);

    const double bNorm = euclideanNorm(b);
    if (bNorm == 0.0) {  // b = 0 — решение x = 0
        result.converged = true;
        return result;
    }

    for (int k = 0;; ++k) {
        const Vector r = residual(A, result.x, b);
        const double relative = euclideanNorm(r) / bNorm;
        result.iterations = k;
        result.relativeResidual = relative;

        if (relative < eps) {
            result.converged = true;
            break;
        }
        if (!isfinite(relative) || relative > kDivergenceFactor) {
            result.diverged = true;
            break;
        }
        if (k == maxIter) {
            break;
        }

        for (size_t i = 0; i < n; ++i) {
            result.x[i] -= tau * r[i];
        }
    }
    return result;
}

double optimalTau(const EigenBounds& bounds) {
    return 2.0 / (bounds.min + bounds.max);
}

double convergenceRate(const EigenBounds& bounds) {
    return (bounds.max - bounds.min) / (bounds.max + bounds.min);
}

long long theoreticalIterations(double rho, double eps) {
    if (rho <= 0.0) {
        return 1;
    }
    if (rho >= 1.0) {
        return -1;  // сходимость не гарантирована
    }
    return static_cast<long long>(ceil(log(1.0 / eps) / log(1.0 / rho)));
}

optional<IterationResult> solveOptimal(const Matrix& A, const Vector& b,
                                       double eps, int maxIter) {
    if (!isSymmetric(A)) {
        return nullopt;
    }

    const EigenBounds bounds = estimateEigenBounds(A);
    if (bounds.min <= 0.0) {
        return nullopt;
    }

    IterationResult result = simpleIteration(A, b, optimalTau(bounds), eps, maxIter);
    result.bounds = bounds;
    result.rho = convergenceRate(bounds);
    result.theoreticalIterations = theoreticalIterations(result.rho, eps);
    return result;
}
