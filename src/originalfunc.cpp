#include "../include/SciCalc/originalfunc.hpp"

namespace sci_calc {

OriginalFunc::OriginalFunc(const std::string& n, const std::vector<int>& var_index, const NodePtr& node)
    : name(n), var_id(var_index) {
    content = std::make_unique<Node>(*node);
}

}  // namespace sci_calc
