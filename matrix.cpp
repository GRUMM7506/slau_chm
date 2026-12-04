#include "matrix.h"

#include <algorithm>
#include <cassert>
#include <utility>

Matrix::Matrix(std::size_t size)
    : size_(size), elements_(size * size, 0.0) {}

std::size_t Matrix::size() const {
    return size_;
}

double& Matrix::operator()(std::size_t row, std::size_t col) {
    assert(row < size_ && col < size_);
    return elements_[row * size_ + col];
}

double Matrix::operator()(std::size_t row, std::size_t col) const {
    assert(row < size_ && col < size_);
    return elements_[row * size_ + col];
}

void Matrix::swapRows(std::size_t first, std::size_t second) {
    assert(first < size_ && second < size_);
    if (first == second) {
        return;
    }
    // строки лежат в памяти подряд, поэтому меняем два непрерывных отрезка
    auto firstRow  = elements_.begin() + first * size_;
    auto secondRow = elements_.begin() + second * size_;
    std::swap_ranges(firstRow, firstRow + size_, secondRow);
}

void Matrix::swapColumns(std::size_t first, std::size_t second) {
    assert(first < size_ && second < size_);
    if (first == second) {
        return;
    }
    for (std::size_t row = 0; row < size_; ++row) {
        std::swap((*this)(row, first), (*this)(row, second));
    }
}
