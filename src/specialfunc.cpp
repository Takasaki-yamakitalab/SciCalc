#include "../include/SciCalc/specialfunc.hpp"

namespace sci_calc {

SpecialFunc::SpecialFunc(std::string n, int argc, const std::vector<int>& index,
                         std::function<Complex(const std::vector<NodePtr>&)> f)
    : name(n), arg_num(argc), var_index(index), calc(f) {}

}  // namespace sci_calc
