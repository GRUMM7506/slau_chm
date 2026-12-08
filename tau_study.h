#pragma once

#include "linear_system.h"

using namespace std;

// Доп. задание 2.

// Решает одну систему при разных τ: доли τ_opt и значения около границы 2 / λ_max.
void studyTau(const LinearSystem& system, double eps, int maxIter);

// Как растёт число итераций с ростом обусловленности κ
// (матрицы Гильберта и случайные СПД-матрицы разной размерности).
void studyConditioning(double eps, int maxIter);
