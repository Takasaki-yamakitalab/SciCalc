#include <corecrt_terminate.h>
#include <iostream>
#include "../include/SciCalc/matrix.hpp"
#include "../include/SciCalc/tools.hpp"

namespace sci_calc {

Complex& CMatrix::operator()(int row, int col) {
    if (row < 0 || this->shape_[0] <= row || col < 0 || this->shape_[1] <= col) {
        std::cerr << "[ERROR] Out-of-range access to a matrix" << std::endl;
        std::cerr << "[ERROR] request: (" << row << ", " << col << ")" << std::endl;
        std::cerr << "[ERROR] but the size is: " << this->shape_[0] << "x" << this->shape_[1] << std::endl;
        abort();
    }
    return value_[row * shape_[1] + col];
}
const Complex& CMatrix::operator()(int row, int col) const {
    if (row < 0 || this->shape_[0] <= row || col < 0 || this->shape_[1] <= col) {
        std::cerr << "[ERROR] Out-of-range access to a matrix" << std::endl;
        std::cerr << "[ERROR] request: (" << row << ", " << col << ")" << std::endl;
        std::cerr << "[ERROR] but the size is: " << this->shape_[0] << "x" << this->shape_[1] << std::endl;
        abort();
    }
    return value_[row * shape_[1] + col];
}

Complex& CMatrix::operator[](int index) {
    if (index < 0 || this->value_.size() <= index) {
        std::cerr << "[ERROR] Out-of-range access to a matrix" << std::endl;
        std::cerr << "[ERROR] request: [" << index << "]" << std::endl;
        std::cerr << "[ERROR] but the size is: " << this->value_.size() << std::endl;
        abort();
    }
    return value_[index];
}
const Complex& CMatrix::operator[](int index) const {
    if (index < 0 || this->value_.size() <= index) {
        std::cerr << "[ERROR] Out-of-range access to a matrix" << std::endl;
        std::cerr << "[ERROR] request: [" << index << "]" << std::endl;
        std::cerr << "[ERROR] but the size is: " << this->value_.size() << std::endl;
        abort();
    }
    return value_[index];
}

CMatrix CMatrix::operator-() const {
    CMatrix ret(*this);
    for (auto it : ret.value_) {
        it *= -1.0;
    }
    return ret;
}

CMatrix& CMatrix::operator+=(Complex c) { return *this = *this + c; }
CMatrix& CMatrix::operator+=(const CMatrix& other) { return *this = *this + other; }
CMatrix& CMatrix::operator-=(Complex c) { return *this = *this - c; }
CMatrix& CMatrix::operator-=(const CMatrix& other) { return *this = *this - other; }
CMatrix& CMatrix::operator*=(Complex c) { return *this = *this * c; }
CMatrix& CMatrix::operator*=(const CMatrix& other) { return *this = *this * other; }
CMatrix& CMatrix::operator/=(Complex c) { return *this = *this / c; }

CMatrix operator+(Complex lhs, const CMatrix& rhs) {
    CMatrix ret(rhs);
    for (size_t i = 0; i < ret.value_.size(); i++) {
        ret[i] += lhs;
    }
    return ret;
}
CMatrix operator+(const CMatrix& lhs, Complex rhs) { return rhs + lhs; }
CMatrix operator+(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.is_scalar()) return lhs(0, 0) + rhs;
    if (rhs.is_scalar()) return lhs + rhs(0, 0);
    if (lhs.shape_[0] != rhs.shape_[0] || lhs.shape_[1] != rhs.shape_[1]) {
        std::cerr << "[ERROR] Addition of matrices of different sizes" << std::endl;
        std::cerr << "[ERROR] (" << lhs.rows() << "x" << lhs.cols() << ") + (" << rhs.rows() << "x" << rhs.cols() << ")"
                  << std::endl;
        abort();
    }
    CMatrix ret(lhs);
    for (int i = 0; i < lhs.value_.size(); i++) {
        ret.value_[i] = lhs.value_[i] + rhs.value_[i];
    }
    return ret;
}

CMatrix operator-(Complex lhs, const CMatrix& rhs) {
    CMatrix ret(rhs);
    for (size_t i = 0; i < ret.value_.size(); i++) {
        ret[i] -= lhs;
    }
    return ret;
}
CMatrix operator-(const CMatrix& lhs, Complex rhs) {
    CMatrix ret(lhs);
    for (size_t i = 0; i < ret.value_.size(); i++) {
        ret[i] -= rhs;
    }
    return ret;
}
CMatrix operator-(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.is_scalar()) return lhs(0, 0) - rhs;
    if (rhs.is_scalar()) return lhs - rhs(0, 0);
    if (lhs.shape_[0] != rhs.shape_[0] || lhs.shape_[1] != rhs.shape_[1]) {
        std::cerr << "[ERROR] Subtraction of matrices of different sizes" << std::endl;
        std::cerr << "[ERROR] (" << lhs.rows() << "x" << lhs.cols() << ") - (" << rhs.rows() << "x" << rhs.cols() << ")"
                  << std::endl;
        abort();
    }
    CMatrix ret(lhs);
    for (int i = 0; i < lhs.value_.size(); i++) {
        ret.value_[i] = lhs.value_[i] - rhs.value_[i];
    }
    return ret;
}

CMatrix operator*(Complex lhs, const CMatrix& rhs) {
    CMatrix ret(rhs);
    for (size_t i = 0; i < ret.value_.size(); i++) {
        ret[i] *= lhs;
    }
    return ret;
}
CMatrix operator*(const CMatrix& lhs, Complex rhs) { return rhs * lhs; }
CMatrix operator*(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.is_scalar()) return lhs(0, 0) * rhs;
    if (rhs.is_scalar()) return lhs * rhs(0, 0);
    if (lhs.cols() != rhs.rows()) {
        std::cerr << "[ERROR] Matrix multiplication with incompatible dimensions" << std::endl;
        std::cerr << "[ERROR] (" << lhs.rows() << "x" << lhs.cols() << ") * (" << rhs.rows() << "x" << rhs.cols() << ")"
                  << std::endl;
        abort();
    }
    CMatrix ret(lhs.rows(), rhs.cols());
    for (int k = 0; k < lhs.cols(); k++) {
        for (int i = 0; i < ret.rows(); i++) {
            for (int j = 0; j < ret.cols(); j++) {
                ret(i, j) += lhs(i, k) * rhs(k, j);
            }
        }
    }
    return ret;
}

CMatrix operator/(const CMatrix& lhs, Complex rhs) {
    CMatrix ret(lhs);
    for (size_t i = 0; i < ret.value_.size(); i++) {
        ret[i] /= rhs;
    }
    return ret;
}

std::ostream& operator<<(std::ostream& os, const CMatrix& mat) {
    std::vector<std::vector<std::string>> buff;
    size_t length = 0;
    for (int i = 0; i < mat.rows(); i++) {
        std::vector<std::string> row;
        for (int j = 0; j < mat.cols(); j++) {
            std::string elem = to_string_g(mat(i, j), 12, false);
            if (length < elem.length()) length = elem.length();
            row.push_back(elem);
        }
        buff.push_back(row);
    }
    os << std::endl;
    for (int i = 0; i < buff.size(); i++) {
        os << "  ";
        for (int j = 0; j < buff[i].size(); j++) {
            os << buff[i][j];
            for (int k = 0; k <= length - buff[i][j].length(); k++) {
                os << " ";
            }
        }
        os << std::endl;
    }
    return os;
}

bool operator==(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.rows() != rhs.rows()) return false;
    if (lhs.cols() != rhs.cols()) return false;
    for (size_t i = 0; i < lhs.value_.size(); i++) {
        if (lhs[i] != rhs[i]) return false;
    }
    return true;
}
bool operator!=(const CMatrix& lhs, const CMatrix& rhs) {
    return !(lhs == rhs);
}
}  // namespace sci_calc
