#pragma once

#include <optional>

#include "eigen.h"
#include "linear_system.h"

using namespace std;

// Результат метода простой итерации x⁽ᵏ⁺¹⁾ = x⁽ᵏ⁾ − τ·(A·x⁽ᵏ⁾ − b), x⁽⁰⁾ = 0.
struct IterationResult {
    Vector x;
    double tau = 0.0;
    EigenBounds bounds;                  // оценки λ_min и λ_max (только для τ_opt)
    double rho = 0.0;                    // ρ = (κ − 1) / (κ + 1)
    long long theoreticalIterations = 0; // k_теор = ⌈ln(1/ε) / ln(1/ρ)⌉
    int iterations = 0;                  // фактическое число итераций
    double relativeResidual = 0.0;       // ‖r‖₂ / ‖b‖₂ на последней итерации
    bool converged = false;
    bool diverged = false;               // невязка «улетела» — τ слишком большой
};

// Итерации с заданным τ до ‖r‖₂ / ‖b‖₂ < eps или maxIter итераций.
IterationResult simpleIteration(const Matrix& A, const Vector& b, double tau,
                                double eps, int maxIter);

// Оценивает λ_min, λ_max и решает с τ_opt = 2 / (λ_min + λ_max).
// nullopt — матрица не симметрична или не положительно определена (λ_min ≤ 0).
optional<IterationResult> solveOptimal(const Matrix& A, const Vector& b,
                                       double eps, int maxIter);

double optimalTau(const EigenBounds& bounds);
double convergenceRate(const EigenBounds& bounds);   // ρ
long long theoreticalIterations(double rho, double eps);
