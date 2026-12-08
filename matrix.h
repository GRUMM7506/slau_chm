#pragma once

#include <cstddef>
#include <vector>

using namespace std;

// Квадратная матрица n×n.
// Элементы лежат в одном непрерывном vector: A(i, j) = elements_[i * size_ + j].
class Matrix {
public:
    Matrix() = default;
    explicit Matrix(size_t size);  // матрица size×size, заполненная нулями

    size_t size() const;

    double& operator()(size_t row, size_t col);
    double  operator()(size_t row, size_t col) const;

    // Прямой доступ к элементам (нужен для сравнения указателей и индексации).
    double*       data();
    const double* data() const;

private:
    size_t size_ = 0;
    vector<double> elements_;
};
