#pragma once

#include "linear_system.h"

using namespace std;

// Границы спектра симметричной матрицы: все собственные числа лежат в [min, max].
struct EigenBounds {
    double min = 0.0;
    double max = 0.0;
    bool converged = false;  // степенной метод сошёлся для обеих границ
};

struct PowerMethodResult {
    double eigenvalue = 0.0;
    int iterations = 0;
    bool converged = false;
};

// Степенной метод: наибольшее по модулю собственное число.
// Остановка, когда ‖A·v − λ·v‖ ≤ eps·|λ| (v нормирован, λ — отношение Рэлея).
PowerMethodResult powerMethod(const Matrix& A, double eps = 1e-8, int maxIter = 100000);

// λ_max — степенной метод для A.
// λ_min — степенной метод для B = λ_max·I − A: его наибольшее собственное число
// μ = λ_max − λ_min, отсюда λ_min = λ_max − μ.
EigenBounds estimateEigenBounds(const Matrix& A, double eps = 1e-8, int maxIter = 100000);

// Грубая оценка по кругам Гершгорина: λ ∈ [min(a_ii − R_i), max(a_ii + R_i)],
// R_i = Σ_{j≠i} |a_ij|.
EigenBounds gershgorinBounds(const Matrix& A);
