#include <stdio.h>
#include "SciCalc/sci_calc_define.hpp"
#include "SciCalc/sci_calc.hpp"

namespace sci_calc {
SciCalc::SciCalc() : is_debug(false) {
    m_path = "";
    init();
}
SciCalc::SciCalc(const std::string& path) : is_debug(false) {
    m_path = path;
    init();
}
SciCalc::SciCalc(int N, const std::string& path) : is_debug(false), m_integral_N(N) {
    m_path = path;
    init();
}
SciCalc::SciCalc(bool debug, const std::string& path) : is_debug(debug) {
    m_path = path;
    init();
}
SciCalc::SciCalc(int N, bool debug, const std::string& path) : is_debug(debug), m_integral_N(N) {
    m_path = path;
    init();
}
int SciCalc::init() {
    this->m_var_id_stack.clear();
    this->set_memory(m_path);
    this->reset_default_mems();
    this->set_math_func_list();
    this->set_special_func_list();
    return 0;
}
int SciCalc::set_path(const std::string& path) {
    this->m_path = path;
    this->set_memory(m_path);
    return 0;
}
SciCalc::~SciCalc() {
    save_memory(m_path);
}

std::string SciCalc::rm_spaces(const std::string& src) {
    std::string buff;
    std::string dst;
    for (size_t i = 0; i < src.size(); i++) {
        if (src[i] >= '!' && src[i] <= '~') {
            buff.push_back(src[i]);
        }
    }
    bool is_number = false;
    for (size_t i = 0; i < buff.size(); i++) {
        if (buff[i] == '(' ||
            buff[i] == '@' ||
            buff[i] == '\\') {
            is_number = false;
            if (dst.size() > 0 &&
                dst[dst.size() - 1] != '(' &&
                dst[dst.size() - 1] != '{' &&
                dst[dst.size() - 1] != '[' &&
                dst[dst.size() - 1] != '+' &&
                dst[dst.size() - 1] != '-' &&
                dst[dst.size() - 1] != '*' &&
                dst[dst.size() - 1] != '/' &&
                dst[dst.size() - 1] != '^' &&
                dst[dst.size() - 1] != '=' &&
                dst[dst.size() - 1] != ':' &&
                dst[dst.size() - 1] != '?' &&
                !ends_with_math_func(dst)) {
                dst += "*";
            }
            dst.push_back(buff[i]);
            continue;
        }
        if (buff[i] == ')') {
            is_number = false;
            dst.push_back(buff[i]);
            if (i < src.size() - 1 &&
                buff[i + 1] != ')' &&
                buff[i + 1] != '}' &&
                buff[i + 1] != ']' &&
                buff[i + 1] != '+' &&
                buff[i + 1] != '-' &&
                buff[i + 1] != '*' &&
                buff[i + 1] != '/' &&
                buff[i + 1] != '^' &&
                buff[i + 1] != '=' &&
                buff[i + 1] != ':' &&
                buff[i + 1] != '?') {
                dst += "*";
            }
            continue;
        }
        if (is_number) {
            if ('a' <= buff[i] && buff[i] <= 'z' ||
                'A' <= buff[i] && buff[i] <= 'Z' ||
                buff[i] == '_' ||
                buff[i] == '~') {
                is_number = false;
                dst += "*";
                dst.push_back(buff[i]);
                continue;
            }
        }
        if (dst.size() == 0 ||
            dst.back() == '+' ||
            dst.back() == '-' ||
            dst.back() == '*' ||
            dst.back() == '/' ||
            dst.back() == '^' ||
            dst.back() == ':' ||
            dst.back() == '=' ||
            dst.back() == '?' ||
            dst.back() == '(' ||
            dst.back() == '{' ||
            dst.back() == '[') {
            if ('0' <= buff[i] && buff[i] <= '9') is_number = true;
            else is_number = false;
        }
        dst.push_back(buff[i]);
    }
    return dst;
}

Complex SciCalc::calc(const std::string& formula) {
    m_var_id_stack.clear();
    std::string buff = rm_spaces(formula);
    this->ast_cache = parse(buff);
    Complex ans = evaluate_node(this->ast_cache);
    assign_memory("preans", get_memory("ans"));
    assign_memory("ans", ans);
    return ans;
}

std::string SciCalc::expand(const std::string& formula) {
    m_var_id_stack.clear();
    uint32_t opt = m_optimizer;
    m_optimizer &= ~OPTIMIZER_CONST_PROPAGATION;
    m_optimizer &= ~OPTIMIZER_COMBINE_LIKE_TERMS;
    this->list_all_var = true;
    std::string buff = rm_spaces(formula);
    this->ast_cache = parse(buff);
    NodePtr ans = std::make_unique<Node>(*this->ast_cache);

    expandPoly(ans);

    m_optimizer = opt;
    this->list_all_var = false;
    return to_string(ans);
}

std::string SciCalc::factorize(const std::string& formula) {
    m_var_id_stack.clear();
    uint32_t opt = m_optimizer;
    m_optimizer &= ~OPTIMIZER_CONST_PROPAGATION;
    m_optimizer &= ~OPTIMIZER_COMBINE_LIKE_TERMS;
    this->list_all_var = true;
    std::string buff = rm_spaces(formula);
    this->ast_cache = parse(buff);
    NodePtr ans = std::make_unique<Node>(*this->ast_cache);
    factorPoly(ans);

    m_optimizer = opt;
    this->list_all_var = false;
    return to_string(ans);
}

std::string SciCalc::calc_string(const std::string& formula, const int precision) {
    Complex ans = calc(formula);
    return to_string_g(ans, precision);
}
}  // namespace sci_calc
