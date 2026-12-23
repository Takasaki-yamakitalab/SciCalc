#include "SciCalc/matrix.hpp"
#include <initializer_list>
#include "SciCalc/sci_calc.hpp"
#include "SciCalc/sci_calc_define.hpp"

namespace sci_calc {

static Complex det_impl(const CMatrix& x) {
    int rows = x.rows();
    int cols = x.cols();
    if (rows != cols) return NAN;
    if (rows == 1) return x(0, 0);
    CMatrix temp(rows - 1, cols - 1);
    for (int i = 0; i < rows; i++) {
        temp += (i % 2 == 0 ? 1.0 : -1.0) * x(i, 0) * x.submat(i, 0);
    }
    return det_impl(temp);
}
static Complex conjugate(Complex c) {
    return {c.real(), -c.imag()};
}
static std::vector<Complex> conjugate(const std::vector<Complex>& v) {
    std::vector<Complex> ret(v);
    for (size_t i = 0; i < v.size(); i++) {
        ret[i] = { v[i].real(), -v[i].imag() };
    }
    return ret;
}
static Complex inner_product(const std::vector<Complex>& a, const std::vector<Complex>& b) {
    if (a.size() != b.size()) return 0.0;
    size_t n = a.size();
    Complex ret = a[0] * b[0];
    for (size_t i = 1; i < n; i++) {
        ret += a[i] * conjugate(b[i]);
    }
    return ret;
}
static Complex l2norm(const std::vector<Complex>& v) {
    return std::sqrt(inner_product(v, v));
}
static std::vector<Complex> sub(const std::vector<Complex>& a, const std::vector<Complex>& b) {
    if (a.size() != b.size()) return {};
    size_t n = a.size();
    std::vector<Complex> ret(n);
    for (size_t i = 0; i < n; i++) {
        ret[i] = a[i] - b[i];
    }
    return ret;
}
static std::vector<Complex> mul(const std::vector<Complex>& x, Complex a) {
    size_t n = x.size();
    std::vector<Complex> ret(n);
    for (size_t i = 0; i < n; i++) {
        ret[i] = x[i] * a;
    }
    return ret;
}
static std::vector<Complex> div(const std::vector<Complex>& x, Complex a) {
    size_t n = x.size();
    std::vector<Complex> ret(n);
    for (size_t i = 0; i < n; i++) {
        ret[i] = x[i] / a;
    }
    return ret;
}

CMatrix::CMatrix(int rows, int cols) : shape_{rows, cols}, value_(rows * cols, 0.0) {}
CMatrix::CMatrix(Complex val) : shape_{1, 1}, value_(1, val) {}

CMatrix CMatrix::zeros(int N) { return CMatrix(N, N); }
CMatrix CMatrix::zeros(int rows, int cols) { return CMatrix(rows, cols); }
CMatrix CMatrix::identity(int N) {
    CMatrix ret = CMatrix::zeros(N, N);
    for (int i = 0; i < N; i++) {
        ret(i, i) = 1.0;
    }
    return ret;
}
CMatrix CMatrix::diag(const std::vector<Complex>& diag_elems) {
    CMatrix ret = CMatrix::zeros((int)diag_elems.size(), (int)diag_elems.size());
    for (int i = 0; i < diag_elems.size(); i++) {
        ret(i, i) = diag_elems[i];
    }
    return ret;
}
CMatrix CMatrix::make(std::string formula, SciCalc& calc) {
    if (formula[0] != '[' || formula.back() != ']') return CMatrix();
    formula.erase(0, 1);
    formula.pop_back();
    int n = 1;
    int elems = 1;
    for (char& c : formula) {
        if (c == ',') elems++;
        if (c == ';') {
            elems++;
            n++;
        }
    }
    int m = elems / n;
    CMatrix ret(n, m);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m - 1; j++) {
            size_t pos = formula.find(',');
            if (pos == std::string::npos) return CMatrix();
            ret(i, j) = calc.calc(formula.substr(0, pos), false);
            formula = formula.substr(pos + 1);
        }
        if (i == n - 1) break;
        size_t pos = formula.find(';');
        if (pos == std::string::npos) return CMatrix();
        ret(i, m - 1) = calc.calc(formula.substr(0, pos), false);
        formula = formula.substr(pos + 1);
    }
    ret(n - 1, m - 1) = calc.calc(formula, false);
    return ret;
}

int CMatrix::rows() const {
    return shape_[0];
}
int CMatrix::cols() const {
    return shape_[1];
}
bool CMatrix::is_empty() const {
    if (shape_[0] == 0 || shape_[1] == 0) return true;
    if (value_.size() == 0) return true;
    return false;
}
bool CMatrix::is_zero() const {
    if (this->is_empty()) return true;
    for (const auto& it : value_) {
        if (it != 0.0) return false;
    }
    return false;
}
CMatrix CMatrix::get_row(int row) const {
    CMatrix ret(1, this->cols());
    for (int i = 0; i < ret.cols(); i++) {
        ret(0, i) = (*this)(row, i);
    }
    return ret;
}
CMatrix CMatrix::get_col(int col) const {
    CMatrix ret(this->rows(), 1);
    for (int i = 0; i < ret.rows(); i++) {
        ret(i, 0) = (*this)(i, col);
    }
    return ret;
}
CMatrix& CMatrix::vextend(const CMatrix& other) {
    CMatrix ret(this->rows() + other.rows(), std::max(this->cols(), other.cols()));
    for (int i = 0; i < this->rows(); i++) {
        for (int j = 0; j < this->cols(); j++) {
            ret(i, j) = (*this)(i, j);
        }
    }
    for (int i = 0; i < other.rows(); i++) {
        for (int j = 0; j < other.cols(); j++) {
            ret(i + this->rows(), j) = other(i, j);
        }
    }
    return *this = ret;
}
CMatrix& CMatrix::vextend(const std::vector<CMatrix>& others) {
    if (others.empty()) return *this;
    CMatrix ret = *this;
    for (const auto& other : others) {
        ret.vextend(other);
    }
    return *this = ret;
}
CMatrix& CMatrix::hextend(const CMatrix& other) {
    CMatrix ret(std::max(this->rows(), other.rows()), this->cols() + other.cols());
    for (int i = 0; i < this->rows(); i++) {
        for (int j = 0; j < this->cols(); j++) {
            ret(i, j) = (*this)(i, j);
        }
    }
    for (int i = 0; i < other.rows(); i++) {
        for (int j = 0; j < other.cols(); j++) {
            ret(i, j + this->cols()) = other(i, j);
        }
    }
    return *this = ret;
}
CMatrix& CMatrix::hextend(const std::vector<CMatrix>& others) {
    if (others.empty()) return *this;
    CMatrix ret = *this;
    for (const auto& other : others) {
        ret.hextend(other);
    }
    return *this = ret;
}
CMatrix& CMatrix::resize(int rows, int cols) {
    if (rows == this->rows() && cols == this->cols()) return *this;
    CMatrix ret(rows, cols);
    for (int i = 0; i < std::min(this->rows(), ret.rows()); i++) {
        for (int j = 0; j < std::min(this->cols(), ret.cols()); j++) {
            ret(i, j) = (*this)(i, j);
        }
    }
    return *this = ret;
}
CMatrix CMatrix::submat(int row, int col) const {
    CMatrix ret(this->shape_[0] - 1, this->shape_[1] - 1);
    int y = 0;
    for (int i = 0; i < this->shape_[0]; i++) {
        if (i == row) continue;
        int x = 0;
        for (int j = 0; j < this->shape_[1]; j++) {
            if (j == col) continue;
            ret.value_[y * ret.shape_[1] + x] = this->value_[i * this->shape_[1] + j];
            x++;
        }
        y++;
    }
    return ret;
}
Complex CMatrix::det() const {
    return det_impl(*this);
}
CMatrix CMatrix::transpose() const {
    CMatrix ret(this->cols(), this->rows());
    for (int i = 0; i < this->cols(); i++) {
        for (int j = 0; j < this->rows(); j++) {
            ret(i, j) = (*this)(j, i);
        }
    }
    return ret;
}
CMatrix CMatrix::inv() const {
    if (this->rows() != this->cols()) {
        std::cerr << "[ERROR] Inverse of a non-square matrix" << std::endl;
        std::cerr << "[ERROR] (" << this->rows() << "x" << this->cols() << ")" << std::endl;
        abort();
    }
    const int N = this->rows();
    CMatrix Q(N, N);
    CMatrix R(N, N);
    qr_decomposition(*this, Q, R);
    CMatrix invR = CMatrix::zeros(N, N);
    for (int j = N - 1; j >= 0; j--) {
        invR(j, j) = 1.0 / R(j, j);
        for (int i = j - 1; i >= 0; i--) {
            invR(i, j) = -R(i, j + 1) * invR(i + 1, j);
            for (int k = i + 2; k <= j; k++) {
                invR(i, j) += R(i, k) * invR(k, j);
            }
            invR(i, j) /= R(i, i);
        }
    }
    return invR * Q.transpose();
}

int CMatrix::qr_decomposition(const CMatrix &mat, CMatrix &Q, CMatrix &R) {
    const int N = mat.rows();
    const int M = mat.cols();
    std::vector<std::vector<Complex>> A(M, std::vector<Complex>(N));
    std::vector<std::vector<Complex>> E(M, std::vector<Complex>(N));
    std::vector<Complex> E_norm(M);
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            A[i][j] = mat(j, i);
        }
    }
    E_norm[0] = l2norm(A[0]);
    E[0] = div(A[0], E_norm[0]);
    for (int k = 1; k < M; k++) {
        E[k] = A[k];
        for (int i = 0; i < k; i++) {
            E[k] = sub(E[k], mul(E[i], inner_product(A[k], E[i])));
        }
        E_norm[k] = l2norm(E[k]);
        E[k] = div(E[k], E_norm[k]);
    }
    Q = CMatrix(N, M);
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            Q(j, i) = E[i][j];
        }
    }
    R = Q.transpose() * mat;
    return 0;
}

CMatrix CMatrix::vertcat(std::initializer_list<CMatrix> X) {
    CMatrix ret;
    for (const CMatrix& x : X) {
        ret.vextend(x);
    }
    return ret;
}
CMatrix CMatrix::vertcat(const std::vector<CMatrix>& X) {
    CMatrix ret;
    ret.vextend(X);
    return ret;
}
CMatrix CMatrix::horzcat(std::initializer_list<CMatrix> X) {
    CMatrix ret;
    for (const CMatrix& x : X) {
        ret.hextend(x);
    }
    return ret;
}
CMatrix CMatrix::horzcat(const std::vector<CMatrix>& X) {
    CMatrix ret;
    ret.hextend(X);
    return ret;
}
CMatrix CMatrix::submat(const CMatrix& x, int row, int col) { return x.submat(row, col); }
Complex CMatrix::det(const CMatrix& x) { return x.det(); }
CMatrix CMatrix::transpose(const CMatrix& x) { return x.transpose(); }
CMatrix CMatrix::inv(const CMatrix& x) { return x.inv(); }

size_t CMatrixHash::operator()(const CMatrix& mat) const {
    size_t h = std::hash<int>()(mat.rows());
    h ^= std::hash<int>()(mat.cols()) + 0x9e3779b9 + (h << 6) + (h >> 2);
    for (int i = 0; i < mat.rows(); i++) {
        for (int j = 0; j < mat.cols(); j++) {
            h ^= ComplexHash()(mat(i, j)) + 0x9e3779b9 + (h << 6) + (h >> 2);
        }
    }
    return h;
};

}  // namespace sci_calc
