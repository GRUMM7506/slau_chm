#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "matrix.h"

using namespace std;

using Vector = vector<double>;

// Система Ax = b, A — симметричная положительно определённая матрица.
// exactSolution заполнено, если точное решение известно заранее
// (случайное заполнение и заполнение по формуле).
struct LinearSystem {
    Matrix A;
    Vector b;
    optional<Vector> exactSolution;
};

// ---------- Формирование исходных данных ----------
// nullopt — ошибка ввода (некорректные данные, файл не открылся,
// не хватает чисел, матрица не симметрична).

optional<LinearSystem> readFromConsole();
optional<LinearSystem> readFromFile(const string& path);
LinearSystem generateRandom(size_t size);     // симметричная с диагональным преобладанием, x_i = (-1)^i, b = A·x
LinearSystem generateByFormula(size_t size);  // a_ij = 1 / (1 + i + j), b_i = Σ a_ij · (-1)^j

bool isSymmetric(const Matrix& A, double tolerance = 1e-12);

// ---------- Вывод ----------

void printSystem(const LinearSystem& system);  // при больших n — только часть матрицы
void printVector(const Vector& vec);

// ---------- Операции ----------

Vector multiply(const Matrix& A, const Vector& x);  // A·x

// ---------- Оценка результата ----------

Vector residual(const Matrix& A, const Vector& x, const Vector& b);  // r = Ax − b

double euclideanNorm(const Vector& vec);
double manhattanNorm(const Vector& vec);
double chebyshevNorm(const Vector& vec);
