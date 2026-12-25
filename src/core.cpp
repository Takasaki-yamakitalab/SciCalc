#include <stdio.h>
#include "../include/SciCalc/core.hpp"
#include "../include/SciCalc/defines.hpp"
#include "../include/SciCalc/tools.hpp"

namespace sci_calc {
SciCalc::SciCalc() : is_debug(false) {
    m_path = "";
    init();
}
SciCalc::SciCalc(const std::string& path, bool save) : is_debug(false), auto_save(save) {
    m_path = path;
    init();
}
SciCalc::SciCalc(int N, const std::string& path, bool save) : is_debug(false), m_integral_N(N), auto_save(save) {
    m_path = path;
    init();
}
SciCalc::SciCalc(bool debug, const std::string& path, bool save) : is_debug(debug), auto_save(save) {
    m_path = path;
    init();
}
SciCalc::SciCalc(int N, bool debug, const std::string& path, bool save) : is_debug(debug), m_integral_N(N), auto_save(save) {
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
int SciCalc::set_angular_unit(int unit) {
    this->angular_unit = unit;
    assign_memory("~radian", convert_angular_unit(1.0, RADIAN, this->angular_unit));
    assign_memory("~degree", convert_angular_unit(1.0, DEGREE, this->angular_unit));
    assign_memory("~gradian", convert_angular_unit(1.0, GRADIAN, this->angular_unit));
    return this->angular_unit;
}
int SciCalc::get_angular_unit() {
    return this->angular_unit;
}
SciCalc::~SciCalc() {
    if (this->auto_save) save_memory(m_path);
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
        if (dst.size() == 0 || ends_with_bracket(dst) || ends_with_operator(dst) || ends_with_math_func(dst)) {
            if ('0' <= buff[i] && buff[i] <= '9') is_number = true;
            else is_number = false;
        }
        if (ends_with(dst, ')')) {
            if (!is_close_bracket(buff[i]) && !is_operator(buff[i])) dst += "&";    // Implicit product
        }
        if (ends_with(dst, '}')) {
            if (!is_close_bracket(buff[i]) && !is_operator(buff[i]) && buff[i] != '{') dst += "&";  // Implicit product
        }
        if (is_number) {
            if (buff[i] == '@' ||
                buff[i] == '\\' ||
                buff[i] == '_' ||
                buff[i] == '~' ||
                is_alphabet(buff[i]) ||
                is_open_bracket(buff[i])) dst += "&";   // Implicit product
        }
        if (ends_with_alphabet(dst) && !ends_with_math_func(dst) || ends_with(dst, '_')) {
            if (buff[i] == '@' ||
                buff[i] == '\\' ||
                buff[i] == '(') dst += "&"; // Implicit product
        }
        dst.push_back(buff[i]);
        if (is_number) {
            if (!('0' <= buff[i] && buff[i] <= '9' || buff[i] == '.')) is_number = false;
        }
    }
    return dst;
}

Complex SciCalc::calc(const std::string& formula, const bool reload_ans) {
    m_var_id_stack.clear();
    std::string buff = rm_spaces(formula);
    if (is_debug) std::cout << "[DEBUG] formula: " << buff << std::endl;
    this->ast_cache = parse(buff);
    Complex ans = evaluate_node(this->ast_cache);
    if (reload_ans) {
        assign_memory("preans", get_memory("ans"));
        assign_memory("ans", ans);
    }
    assign_memory("~radian", convert_angular_unit(1.0, RADIAN, this->angular_unit));
    assign_memory("~degree", convert_angular_unit(1.0, DEGREE, this->angular_unit));
    assign_memory("~gradian", convert_angular_unit(1.0, GRADIAN, this->angular_unit));
    return ans;
}
CMatrix SciCalc::calc_matrix(const std::string& formula) {
    m_var_id_stack.clear();
    uint32_t opt = m_optimizer;
    m_optimizer &= ~OPTIMIZER_COMBINE_LIKE_TERMS;
    this->list_all_var = true;
    std::string buff = rm_spaces(formula);
    if (is_debug) std::cout << "[DEBUG] formula: " << buff << std::endl;
    this->ast_cache = parse(buff);
    CMatrix ans = evaluate_node_matrix(this->ast_cache);
    assign_memory_matrix("preans", get_memory_matrix("ans"));
    assign_memory_matrix("ans", ans);
    assign_memory_matrix("~radian", convert_angular_unit(1.0, RADIAN, this->angular_unit));
    assign_memory_matrix("~degree", convert_angular_unit(1.0, DEGREE, this->angular_unit));
    assign_memory_matrix("~gradian", convert_angular_unit(1.0, GRADIAN, this->angular_unit));
    m_optimizer = opt;
    this->list_all_var = false;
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
