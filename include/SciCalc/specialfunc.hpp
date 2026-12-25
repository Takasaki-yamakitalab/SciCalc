#pragma once

#include <string>
#include <vector>
#include <functional>
#include "./complex.hpp"
#include "./matrix.hpp"
#include "./node.hpp"

namespace sci_calc {

struct SpecialFunc {
    std::string name;
    int arg_num;  // -1 for variable-length arguments

    // The argument indicated by var_index is treated as a variable
    // and will not be folded during the optimization.
    // However, if var_index[0] is -1, then any argument not included
    // in var_index is treated as a variable.
    // For example, if you wish to treat all arguments except the
    // first (index 0) and the last as variables, you would set
    // `var_index = {-1, 0, -1}`.
    std::vector<int> var_index;
    std::function<Complex(const std::vector<NodePtr>&)> calc;
    std::function<CMatrix(const std::vector<NodePtr>&)> calc_matrix;
    SpecialFunc(std::string name, int argc, const std::vector<int>& index,
                std::function<Complex(const std::vector<NodePtr>&)> f);
    SpecialFunc(std::string name, int argc, const std::vector<int>& index,
                std::function<Complex(const std::vector<NodePtr>&)> f,
                std::function<CMatrix(const std::vector<NodePtr>&)> f_mat);
};

}  // namespace sci_calc
