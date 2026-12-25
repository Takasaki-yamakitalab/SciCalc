#include <cmath>
#include <stdio.h>
#include "../include/SciCalc/core.hpp"
#include "../include/SciCalc/tools.hpp"

namespace sci_calc {
int SciCalc::set_math_func_list() {
    // mathematical functions
    // sort by longest name first
    // all mathematical function names begin with '@'.
    auto ignore_eps = [](Complex x, double eps = 1e-15) -> Complex {
        if (std::abs(x) < eps) return 0.0;
        return x;
    };

    this->m_functions.emplace_back("@arcsinh",  [](Complex x) { return asinh(x); });
    this->m_functions.emplace_back("@arccosh",  [](Complex x) { return acosh(x); });
    this->m_functions.emplace_back("@arctanh",  [](Complex x) { return atanh(x); });
    this->m_functions.emplace_back("@arcsin",   [&](Complex x) { return convert_angular_unit(asin(x), RADIAN, this->angular_unit); });
    this->m_functions.emplace_back("@arccos",   [&](Complex x) { return convert_angular_unit(acos(x), RADIAN, this->angular_unit); });
    this->m_functions.emplace_back("@arctan",   [&](Complex x) { return convert_angular_unit(atan(x), RADIAN, this->angular_unit); });
    this->m_functions.emplace_back("@gamma",    [](Complex x) { return tgamma(x.real()); });
    this->m_functions.emplace_back("@sinh",     [](Complex x) { return sinh(x); });
    this->m_functions.emplace_back("@cosh",     [](Complex x) { return cosh(x); });
    this->m_functions.emplace_back("@tanh",     [](Complex x) { return tanh(x); });
    this->m_functions.emplace_back("@sqrt",     [](Complex x) { return sqrt(x); });
    this->m_functions.emplace_back("@cbrt",     [](Complex x) { return pow(x, 1/3); });
    this->m_functions.emplace_back("@sin",      [&](Complex x) { return ignore_eps(sin(convert2radian(x, this->angular_unit))); });
    this->m_functions.emplace_back("@cos",      [&](Complex x) { return ignore_eps(cos(convert2radian(x, this->angular_unit))); });
    this->m_functions.emplace_back("@tan",      [&](Complex x) { return ignore_eps(tan(convert2radian(x, this->angular_unit))); });
    this->m_functions.emplace_back("@log",      [](Complex x) { return log10(x); });
    this->m_functions.emplace_back("@exp",      [](Complex x) { return exp(x); });
    this->m_functions.emplace_back("@abs",      [](Complex x) { return sqrt(x.real() * x.real() + x.imag() * x.imag()); });
    this->m_functions.emplace_back("@ln",       [](Complex x) { return log(x); });

    // error
    this->m_functions.emplace_back("", [](Complex x) {
        (void)x;
        fprintf(stderr, "[ERROR] Undefined function name.\n");
        return NAN;
    });

    return 0;
}
int SciCalc::add_math_func_to_list(const MathFunc& func) {
    for (int i = 0; i < m_functions.size(); i++) {
        if (func.name.size() <= m_functions[i].name.size()) {
            m_functions.insert(m_functions.begin() + i, func);
            return 0;
        }
    }
    m_functions.push_back(func);
    return 0;
}

bool SciCalc::ends_with_math_func(const std::string& str) {
    if (str.find("@") == std::string::npos) return false;
    for (int i = 0; i < m_functions.size() - 1; i++) {
        if (str.size() < m_functions[i].name.size()) continue;
        if (str.rfind(m_functions[i].name) ==
            str.size() - m_functions[i].name.size()) {
            return true;
        }
    }
    return false;
}

int SciCalc::detect_func(const std::string& func) {
    int id;
    for (id = 0; id < m_functions.size(); id++) {
        if (func.find(m_functions[id].name) == 0) return id;
    }
    return (int)m_functions.size() - 1;
}

std::string SciCalc::rm_func_name(std::string& func) {
    int id = detect_func(func);
    size_t nameLen = m_functions[id].name.size();
    if (nameLen == 0) return func.erase(0);
    return func.erase(0, nameLen);
}

int SciCalc::permutation(double n, double r) {
    return permutation((int)(n + 0.5), (int)(r + 0.5));
}
int SciCalc::combination(double n, double r) {
    return combination((int)(n + 0.5), (int)(r + 0.5));
}

int SciCalc::permutation(int n, int r) {
    int ans = 1;
    for (int i = 0; i < r; i++) {
        ans *= (n - i);
    }
    return ans;
}
int SciCalc::combination(int n, int r) {
    return permutation(n, r) / permutation(r, r);
}
}  // namespace sci_calc
