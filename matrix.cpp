#include "matrix.h"

#include <cassert>

using namespace std;

Matrix::Matrix(size_t size)
    : size_(size), elements_(size * size, 0.0) {}

size_t Matrix::size() const {
    return size_;
}

double& Matrix::operator()(size_t row, size_t col) {
    assert(row < size_ && col < size_);
    return elements_[row * size_ + col];
}

double Matrix::operator()(size_t row, size_t col) const {
    assert(row < size_ && col < size_);
    return elements_[row * size_ + col];
}

double* Matrix::data() {
    return elements_.data();
}

const double* Matrix::data() const {
    return elements_.data();
}
