#include "../include/SciCalc/core.hpp"

namespace sci_calc {

CMatrix SciCalc::make_matrix(std::string formula) {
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
            ret(i, j) = this->calc(formula.substr(0, pos), false);
            formula = formula.substr(pos + 1);
        }
        if (i == n - 1) break;
        size_t pos = formula.find(';');
        if (pos == std::string::npos) return CMatrix();
        ret(i, m - 1) = this->calc(formula.substr(0, pos), false);
        formula = formula.substr(pos + 1);
    }
    ret(n - 1, m - 1) = this->calc(formula, false);
    return ret;
}

}  // namespace sci_calc
