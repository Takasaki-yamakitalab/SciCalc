#include "SciCalc/matrix.hpp"
#include "SciCalc/sci_calc.hpp"
#include "SciCalc/sci_calc_define.hpp"

namespace sci_calc {

static CMatrix det_impl(const CMatrix& x) {
    int rows = x.rows();
    int cols = x.cols();
    if (rows != cols) return CMatrix();
    if (rows == 1) return x;
    CMatrix ret(rows - 1, cols - 1);
    for (int i = 0; i < rows; i++) {
        ret += (i % 2 == 0 ? 1.0 : -1.0) * x(i, 0) * x.submat(i, 0);
    }
    return ret;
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

CMatrix::CMatrix(int rows, int cols) : shape{rows, cols}, value(rows * cols, 0.0) {}
CMatrix::CMatrix(Complex val) : shape{1, 1}, value(1, val) {}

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
            ret(i, j) = calc.calc(formula.substr(0, pos));
            formula = formula.substr(pos + 1);
        }
        if (i == n - 1) break;
        size_t pos = formula.find(';');
        if (pos == std::string::npos) return CMatrix();
        ret(i, m - 1) = calc.calc(formula.substr(0, pos));
        formula = formula.substr(pos + 1);
    }
    ret(n - 1, m - 1) = calc.calc(formula);
    return ret;
}

int CMatrix::rows() const {
    return shape[0];
}
int CMatrix::cols() const {
    return shape[1];
}
bool CMatrix::is_empty() const {
    if (shape[0] == 0 || shape[1] == 0) return true;
    if (value.size() == 0) return true;
    return false;
}
bool CMatrix::is_zero() const {
    if (this->is_empty()) return true;
    for (const auto& it : value) {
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
CMatrix CMatrix::submat(int row, int col) const {
    CMatrix ret(this->shape[0] - 1, this->shape[1] - 1);
    int y = 0;
    for (int i = 0; i < this->shape[0]; i++) {
        if (i == row) continue;
        int x = 0;
        for (int j = 0; j < this->shape[1]; j++) {
            if (j == col) continue;
            ret.value[y * ret.shape[1] + x] = this->value[i * this->shape[1] + j];
            x++;
        }
        y++;
    }
    return ret;
}
Complex CMatrix::det() const {
    return det_impl(*this)(0, 0);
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

CMatrix CMatrix::submat(const CMatrix& x, int row, int col) { return x.submat(row, col); }
Complex CMatrix::det(const CMatrix& x) { return x.det(); }
CMatrix CMatrix::transpose(const CMatrix& x) { return x.transpose(); }
CMatrix CMatrix::inv(const CMatrix& x) { return x.inv(); }

size_t CMatrixHash::operator()(const CMatrix& mat) const {
    size_t h = std::hash<int>()(mat.shape[0]);
    h ^= std::hash<int>()(mat.shape[1]) + 0x9e3779b9 + (h << 6) + (h >> 2);
    for (const auto& it : mat.value) {
        h ^= ComplexHash()(it) + 0x9e3779b9 + (h << 6) + (h >> 2);
    }
    return h;
};

}  // namespace sci_calc
