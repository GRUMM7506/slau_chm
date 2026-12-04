#pragma once

#include <cstddef>
#include <vector>

// Квадратная матрица n×n.
// Элементы лежат в одном непрерывном std::vector: A(i, j) = elements_[i * size_ + j].
class Matrix {
public:
    Matrix() = default;
    explicit Matrix(std::size_t size);  // матрица size×size, заполненная нулями

    std::size_t size() const;

    double& operator()(std::size_t row, std::size_t col);
    double  operator()(std::size_t row, std::size_t col) const;

    void swapRows(std::size_t first, std::size_t second);
    void swapColumns(std::size_t first, std::size_t second);

private:
    std::size_t size_ = 0;
    std::vector<double> elements_;
};

// TODO: реализация в matrix.cpp (этап «Класс Matrix»)
