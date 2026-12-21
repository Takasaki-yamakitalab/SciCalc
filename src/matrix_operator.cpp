#include <corecrt_terminate.h>
#include <cassert>
#include <iostream>
#include "SciCalc/matrix.hpp"
#include "SciCalc/sci_calc_define.hpp"

namespace sci_calc {

Complex& CMatrix::operator()(int row, int col) { return value[row * shape[1] + col]; }
const Complex& CMatrix::operator()(int row, int col) const { return value[row * shape[1] + col]; }

CMatrix CMatrix::operator-() const {
    CMatrix ret(*this);
    for (auto it : ret.value) {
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
    for (auto it : ret.value) {
        it += lhs;
    }
    return ret;
}
CMatrix operator+(const CMatrix& lhs, Complex rhs) { return rhs + lhs; }
CMatrix operator+(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.shape[0] != rhs.shape[0] || lhs.shape[1] != rhs.shape[1]) {
        std::cerr << "[ERROR] Addition of matrices of different sizes" << std::endl;
        std::cerr << "[ERROR] (" << lhs.rows() << "x" << lhs.cols() << ") + (" << rhs.rows() << "x" << rhs.cols() << ")"
                  << std::endl;
        abort();
    }
    CMatrix ret(lhs);
    for (int i = 0; i < lhs.value.size(); i++) {
        ret.value[i] = lhs.value[i] + rhs.value[i];
    }
    return ret;
}

CMatrix operator-(Complex lhs, const CMatrix& rhs) {
    CMatrix ret(rhs);
    for (auto it : ret.value) {
        it -= lhs;
    }
    return ret;
}
CMatrix operator-(const CMatrix& lhs, Complex rhs) {
    CMatrix ret(lhs);
    for (auto it : ret.value) {
        it -= rhs;
    }
    return ret;
}
CMatrix operator-(const CMatrix& lhs, const CMatrix& rhs) {
    if (lhs.shape[0] != rhs.shape[0] || lhs.shape[1] != rhs.shape[1]) {
        std::cerr << "[ERROR] Subtraction of matrices of different sizes" << std::endl;
        std::cerr << "[ERROR] (" << lhs.rows() << "x" << lhs.cols() << ") - (" << rhs.rows() << "x" << rhs.cols() << ")"
                  << std::endl;
        abort();
    }
    CMatrix ret(lhs);
    for (int i = 0; i < lhs.value.size(); i++) {
        ret.value[i] = lhs.value[i] - rhs.value[i];
    }
    return ret;
}

CMatrix operator*(Complex lhs, const CMatrix& rhs) {
    CMatrix ret(rhs);
    for (auto it : ret.value) {
        it *= lhs;
    }
    return ret;
}
CMatrix operator*(const CMatrix& lhs, Complex rhs) { return rhs * lhs; }
CMatrix operator*(const CMatrix& lhs, const CMatrix& rhs) {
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
                ret(i, j) = lhs(i, k) * rhs(k, j);
            }
        }
    }
    return ret;
}

CMatrix operator/(const CMatrix& lhs, Complex rhs) {
    CMatrix ret(lhs);
    for (auto it : ret.value) {
        it /= rhs;
    }
    return ret;
}
}  // namespace sci_calc
