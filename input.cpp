#include "linear_system.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace std;

namespace {

// Читает n, затем n·n элементов матрицы и n элементов b.
// prompt = true — выводит подсказки (ввод с клавиатуры).
optional<LinearSystem> readSystem(istream& in, bool prompt) {
    if (prompt) {
        cout << "Введите размерность n: ";
    }
    long long n = 0;
    if (!(in >> n) || n <= 0) {
        cerr << "Ошибка: размерность должна быть целым положительным числом.\n";
        return nullopt;
    }
    const size_t size = static_cast<size_t>(n);

    LinearSystem system;
    system.A = Matrix(size);
    system.b = Vector(size);

    if (prompt) {
        cout << "Введите матрицу A построчно (" << size << "×" << size << "):\n";
    }
    for (size_t i = 0; i < size; ++i) {
        for (size_t j = 0; j < size; ++j) {
            if (!(in >> system.A(i, j))) {
                cerr << "Ошибка: не хватает чисел или встречено не число в матрице A"
                     << " (строка " << i + 1 << ", столбец " << j + 1 << ").\n";
                return nullopt;
            }
        }
    }

    if (prompt) {
        cout << "Введите вектор b (" << size << " элем.): ";
    }
    for (size_t i = 0; i < size; ++i) {
        if (!(in >> system.b[i])) {
            cerr << "Ошибка: не хватает чисел или встречено не число в векторе b"
                 << " (элемент " << i + 1 << ").\n";
            return nullopt;
        }
    }

    if (!isSymmetric(system.A)) {
        cerr << "Ошибка: матрица не симметрична, метод неприменим.\n";
        return nullopt;
    }
    return system;
}

}  // namespace

bool isSymmetric(const Matrix& A, double tolerance) {
    const size_t n = A.size();
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const double scale = max({1.0, abs(A(i, j)), abs(A(j, i))});
            if (abs(A(i, j) - A(j, i)) > tolerance * scale) {
                return false;
            }
        }
    }
    return true;
}

optional<LinearSystem> readFromConsole() {
    return readSystem(cin, true);
}

optional<LinearSystem> readFromFile(const string& path) {
    ifstream file(path);
    if (!file.is_open()) {
        cerr << "Ошибка: не удалось открыть файл \"" << path << "\".\n";
        return nullopt;
    }

    optional<LinearSystem> system = readSystem(file, false);
    if (!system) {
        return nullopt;
    }

    double extra = 0.0;
    if (file >> extra) {
        cerr << "Ошибка: в файле больше чисел, чем нужно для системы размерности "
             << system->A.size() << ".\n";
        return nullopt;
    }
    return system;
}
