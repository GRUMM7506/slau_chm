#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "matrix.h"

using Vector = std::vector<double>;

// Система Ax = b. exactSolution заполнено, если точное решение известно заранее
// (случайное заполнение и заполнение по формуле).
struct LinearSystem {
    Matrix A;
    Vector b;
    std::optional<Vector> exactSolution;
};

// ---------- Формирование исходных данных ----------
// std::nullopt — ошибка ввода (некорректные данные, файл не открылся, не хватает чисел).

std::optional<LinearSystem> readFromConsole();
std::optional<LinearSystem> readFromFile(const std::string& path);
LinearSystem generateRandom(std::size_t size);     // x_i = (-1)^i, b = A·x
LinearSystem generateByFormula(std::size_t size);  // a_ij = 1 / (1 + i + j), b_i = Σ a_ij · (-1)^j

// ---------- Вывод ----------

void printSystem(const LinearSystem& system);  // при больших n — только часть матрицы
void printVector(const Vector& vector);

// ---------- Метод Гаусса ----------

enum class PivotStrategy {
    None,    // без выбора главного элемента
    Column,  // по столбцу (перестановка строк)
    Row,     // по строке (перестановка столбцов)
    Full,    // по всей оставшейся матрице
};

// std::nullopt — матрица вырождена.
std::optional<Vector> solveGauss(const Matrix& A, const Vector& b, PivotStrategy strategy);

// ---------- Оценка результата ----------

Vector residual(const Matrix& A, const Vector& x, const Vector& b);  // r = Ax − b

double euclideanNorm(const Vector& vector);
double manhattanNorm(const Vector& vector);
double chebyshevNorm(const Vector& vector);

// TODO (следующие этапы): замер времени и сравнение методов,
//                         сравнение указателей и индексации,
//                         доп. задания 2 и 3
