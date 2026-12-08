#include "linear_system.h"

#include <iomanip>
#include <iostream>

using namespace std;

namespace {

const size_t kFullOutputLimit = 8;  // до такого n выводим всё целиком
const size_t kEdge = 3;             // иначе — первые и последние kEdge строк/столбцов
const int kWidth = 13;
const long long kGap = -1;          // место, где печатается "..."

// Индексы, которые попадут на экран; kGap — пропуск.
vector<long long> visibleIndices(size_t n) {
    vector<long long> indices;
    if (n <= kFullOutputLimit) {
        for (size_t i = 0; i < n; ++i) {
            indices.push_back(static_cast<long long>(i));
        }
        return indices;
    }
    for (size_t i = 0; i < kEdge; ++i) {
        indices.push_back(static_cast<long long>(i));
    }
    indices.push_back(kGap);
    for (size_t i = n - kEdge; i < n; ++i) {
        indices.push_back(static_cast<long long>(i));
    }
    return indices;
}

void printNumber(double value) {
    cout << setw(kWidth) << setprecision(6) << value;
}

void printGap() {
    cout << setw(kWidth) << "...";
}

}  // namespace

void printSystem(const LinearSystem& system) {
    const size_t n = system.A.size();
    const vector<long long> indices = visibleIndices(n);

    cout << "Система " << n << "×" << n;
    if (n > kFullOutputLimit) {
        cout << " (показана часть матрицы)";
    }
    cout << ", A | b:\n";

    for (long long row : indices) {
        if (row == kGap) {
            for (size_t k = 0; k < indices.size(); ++k) {
                printGap();
            }
            cout << "   |";
            printGap();
            cout << '\n';
            continue;
        }
        for (long long col : indices) {
            if (col == kGap) {
                printGap();
            } else {
                printNumber(system.A(static_cast<size_t>(row), static_cast<size_t>(col)));
            }
        }
        cout << "   |";
        printNumber(system.b[static_cast<size_t>(row)]);
        cout << '\n';
    }
}

void printVector(const Vector& vec) {
    cout << '[';
    for (long long i : visibleIndices(vec.size())) {
        if (i == kGap) {
            printGap();
        } else {
            printNumber(vec[static_cast<size_t>(i)]);
        }
    }
    cout << " ]\n";
}
