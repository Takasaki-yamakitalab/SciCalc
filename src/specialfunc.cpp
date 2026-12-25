#include "../include/SciCalc/specialfunc.hpp"

namespace sci_calc {

SpecialFunc::SpecialFunc(std::string n, int argc, const std::vector<int>& index,
                         std::function<Complex(const std::vector<NodePtr>&)> f)
    : name(n), arg_num(argc), var_index(index), calc(f), calc_matrix(f) {}

SpecialFunc::SpecialFunc(std::string n, int argc, const std::vector<int>& index,
                         std::function<Complex(const std::vector<NodePtr>&)> f,
                         std::function<CMatrix(const std::vector<NodePtr>&)> f_mat)
    : name(n), arg_num(argc), var_index(index), calc(f), calc_matrix(f_mat) {}

}  // namespace sci_calc
