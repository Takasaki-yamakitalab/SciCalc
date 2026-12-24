#include "../include/SciCalc/core.hpp"
#include "SciCalc/matrix.hpp"

namespace sci_calc {

CMatrix SciCalc::evaluate_sum_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() != 4) return CMatrix(NAN);
    CMatrix sum(0.0);
    int var_id = children[1]->id;
    int start = (int)(evaluate_node(children[2]).real() + 0.5);
    int end = (int)(evaluate_node(children[3]).real() + 0.5);
    CMatrix memory = m_matrix_memory[var_id];
    for (int i = start; i <= end; i++) {
        m_matrix_memory[var_id] = CMatrix(i);
        sum += evaluate_node_matrix(children[0]);
    }
    m_matrix_memory[var_id] = memory;
    return sum;
}
CMatrix SciCalc::evaluate_prod_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() != 4) return CMatrix(NAN);
    CMatrix prod(1.0);
    int var_id = children[1]->id;
    int start = (int)(evaluate_node(children[2]).real() + 0.5);
    int end = (int)(evaluate_node(children[3]).real() + 0.5);
    CMatrix memory = m_matrix_memory[var_id];
    for (int i = start; i <= end; i++) {
        m_matrix_memory[var_id] = CMatrix(i);
        prod *= evaluate_node_matrix(children[0]);
    }
    m_matrix_memory[var_id] = memory;
    return prod;
}
CMatrix SciCalc::evaluate_int_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() != 4) return CMatrix(NAN);
    int var_id = children[1]->id;
    double start = evaluate_node(children[2]).real();
    double end = evaluate_node(children[3]).real();
    int sign = 1;
    if (start > end) {
        std::swap(start, end);
        sign = -1;
    }
    double dx = (end - start) / this->m_integral_N;
    CMatrix ans(0.0);
    CMatrix memory = m_matrix_memory[var_id];
    m_matrix_memory[var_id] = CMatrix(start);
    ans += evaluate_node_matrix(children[0]);
    m_matrix_memory[var_id] = CMatrix(end);
    ans += evaluate_node_matrix(children[0]);
    ans /= 2.0;
    for (double x = start + dx; x < end; x += dx) {
        m_matrix_memory[var_id] = CMatrix(x);
        ans += evaluate_node_matrix(children[0]);
    }
    ans *= dx;
    m_matrix_memory[var_id] = memory;
    return ans * (double)sign;
}
CMatrix SciCalc::evaluate_diff_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() != 3) return CMatrix(NAN);
    int var_id = children[1]->id;
    Complex x = evaluate_node(children[2]);
    double eps = std::numeric_limits<double>::epsilon();
    double h = std::sqrt(eps) * std::max(std::abs(x), 1.0);
    CMatrix memory = m_matrix_memory[var_id];
    m_matrix_memory[var_id] = x + h;
    CMatrix ans = evaluate_node_matrix(children[0]);
    m_matrix_memory[var_id] = x - h;
    ans -= evaluate_node_matrix(children[0]);
    ans /= 2 * h;
    m_matrix_memory[var_id] = memory;
    return ans;
}
CMatrix SciCalc::evaluate_cfunc_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() < 2) return CMatrix(NAN);
    if (children[0]->type != ND_VAR) return CMatrix(NAN);
    int func_id = children[0]->id;

    auto f = m_original_functions.find(func_id);
    if (f == m_original_functions.end()) return CMatrix(NAN);

    if (f->second.var_id.size() != children.size() - 1) return CMatrix(NAN);
    std::vector<CMatrix> memory;
    for (int i = 0; i < f->second.var_id.size(); i++) {
        memory.push_back(m_matrix_memory[f->second.var_id[i]]);
        m_matrix_memory[f->second.var_id[i]] = evaluate_node_matrix(children[1 + i]);
    }
    CMatrix ans = evaluate_node_matrix(f->second.content);
    for (int i = 0; i < f->second.var_id.size(); i++) {
        m_matrix_memory[f->second.var_id[i]] = memory[i];
    }

    return ans;
}
CMatrix SciCalc::evaluate_abs_node_matrix(const std::vector<NodePtr>& children) {
    if (children.size() != 1) return CMatrix(NAN);
    CMatrix eval = evaluate_node_matrix(children[0]);
    return eval.det();
}

}  // namespace sci_calc
