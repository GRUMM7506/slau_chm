#pragma once

#include <chrono>
#include <cstddef>

using namespace std;

// Время выполнения func в секундах.
template <typename Func>
double measureSeconds(Func&& func) {
    const auto start = chrono::steady_clock::now();
    func();
    const auto finish = chrono::steady_clock::now();
    return chrono::duration<double>(finish - start).count();
}

// Доп. задание 3: решает набор систем разной размерности и обусловленности
// и печатает итоговую таблицу.
void runAutoTests(double eps, int maxIter);

// Умножение матрицы на вектор через A(i, j) и через указатели, repeats раз.
void comparePointerAndIndex(size_t n, int repeats);
