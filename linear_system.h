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

// Симметричная матрица с диагональным преобладанием, x_i = (-1)^i, b = A·x.
// seed задаёт генератор: одинаковый seed — одинаковая матрица (нужно для автотестов).
LinearSystem generateRandom(size_t size, unsigned seed);

// a_ij = 1 / (1 + i + j) (матрица Гильберта), x_j = (-1)^j, b = A·x.
LinearSystem generateByFormula(size_t size);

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

double averageError(const Vector& r);                              // E_avg = ‖r‖₁ / n
Vector errorVector(const Vector& exact, const Vector& computed);  // e = x_exact − x_computed
