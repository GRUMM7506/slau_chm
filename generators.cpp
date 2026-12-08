#include "linear_system.h"

#include <cmath>
#include <random>

using namespace std;

namespace {

// x_i = (-1)^i
Vector alternatingSolution(size_t size) {
    Vector x(size);
    for (size_t i = 0; i < size; ++i) {
        x[i] = (i % 2 == 0) ? 1.0 : -1.0;
    }
    return x;
}

LinearSystem withKnownSolution(Matrix A) {
    LinearSystem system;
    const Vector x = alternatingSolution(A.size());
    system.b = multiply(A, x);
    system.A = move(A);
    system.exactSolution = x;
    return system;
}

}  // namespace

LinearSystem generateRandom(size_t size, unsigned seed) {
    mt19937 generator(seed);
    uniform_real_distribution<double> distribution(-1.0, 1.0);

    Matrix A(size);
    for (size_t i = 0; i < size; ++i) {
        for (size_t j = i + 1; j < size; ++j) {
            const double value = distribution(generator);
            A(i, j) = value;
            A(j, i) = value;
        }
    }

    // a_ii = Σ_{j≠i} |a_ij| + 1: строгое диагональное преобладание
    // и положительная диагональ — значит, матрица положительно определена.
    for (size_t i = 0; i < size; ++i) {
        double radius = 0.0;
        for (size_t j = 0; j < size; ++j) {
            if (j != i) {
                radius += abs(A(i, j));
            }
        }
        A(i, i) = radius + 1.0;
    }

    return withKnownSolution(move(A));
}

LinearSystem generateByFormula(size_t size) {
    Matrix A(size);
    for (size_t i = 0; i < size; ++i) {
        for (size_t j = 0; j < size; ++j) {
            A(i, j) = 1.0 / static_cast<double>(1 + i + j);
        }
    }
    return withKnownSolution(move(A));
}
