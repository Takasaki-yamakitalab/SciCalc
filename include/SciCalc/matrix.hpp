#pragma once

#include "./complex.hpp"
#include <vector>

namespace sci_calc {

class CMatrix {
   private:
    int shape_[2] = {0, 0};
    std::vector<Complex> value_;

   public:
    CMatrix() = default;
    CMatrix(int rows, int cols);
    CMatrix(Complex val);
    CMatrix(const CMatrix& mat) = default;

    static CMatrix zeros(int N);
    static CMatrix zeros(int rows, int cols);
    static CMatrix identity(int N);
    static CMatrix diag(const std::vector<Complex>& diag_elems);

    int rows() const;
    int cols() const;

    bool is_empty() const;
    bool is_zero() const;
    bool is_scalar() const;

    CMatrix ipow(int n) const;
    CMatrix pow(Complex p) const;

    Complex& operator()(int row, int col);
    const Complex& operator()(int row, int col) const;
    Complex& operator[](size_t index);
    const Complex& operator[](size_t index) const;

    CMatrix get_row(int row) const;
    CMatrix get_col(int col) const;

    CMatrix& vextend(const CMatrix& other);
    CMatrix& vextend(const std::vector<CMatrix>& others);
    CMatrix& hextend(const CMatrix& other);
    CMatrix& hextend(const std::vector<CMatrix>& others);

    CMatrix& resize(int rows, int cols);

    CMatrix submat(int row, int col) const;
    Complex det() const;
    CMatrix transpose() const;
    CMatrix inv() const;

    CMatrix operator-() const;

    CMatrix& operator+=(Complex c);
    CMatrix& operator+=(const CMatrix& other);
    CMatrix& operator-=(Complex c);
    CMatrix& operator-=(const CMatrix& other);
    CMatrix& operator*=(Complex c);
    CMatrix& operator*=(const CMatrix& other);
    CMatrix& operator/=(Complex c);

    friend CMatrix operator+(Complex lhs, const CMatrix& rhs);
    friend CMatrix operator+(const CMatrix& lhs, Complex rhs);
    friend CMatrix operator+(const CMatrix& lhs, const CMatrix& rhs);
    friend CMatrix operator-(Complex lhs, const CMatrix& rhs);
    friend CMatrix operator-(const CMatrix& lhs, Complex rhs);
    friend CMatrix operator-(const CMatrix& lhs, const CMatrix& rhs);
    friend CMatrix operator*(Complex lhs, const CMatrix& rhs);
    friend CMatrix operator*(const CMatrix& lhs, Complex rhs);
    friend CMatrix operator*(const CMatrix& lhs, const CMatrix& rhs);
    friend CMatrix operator/(const CMatrix& lhs, Complex rhs);
    friend std::ostream& operator<<(std::ostream& os, const CMatrix& mat);

    friend bool operator==(const CMatrix& lhs, const CMatrix& rhs);
    friend bool operator!=(const CMatrix& lhs, const CMatrix& rhs);

    static CMatrix vertcat(std::initializer_list<CMatrix> X);
    static CMatrix vertcat(const std::vector<CMatrix>& X);
    static CMatrix horzcat(std::initializer_list<CMatrix> X);
    static CMatrix horzcat(const std::vector<CMatrix>& X);
    static CMatrix submat(const CMatrix& x, int row, int col);
    static Complex det(const CMatrix& x);
    static CMatrix transpose(const CMatrix& x);
    static CMatrix inv(const CMatrix& x);
    static int qr_decomposition(const CMatrix& mat, CMatrix& Q, CMatrix& R);
};

struct CMatrixHash {
    size_t operator()(const CMatrix& p) const;
};

}  // namespace sci_calc
