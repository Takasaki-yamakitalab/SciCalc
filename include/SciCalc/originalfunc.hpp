#pragma once

#include <string>
#include <vector>
#include "./node.hpp"

namespace sci_calc {

struct OriginalFunc {
    std::string name = "";
    std::vector<int> var_id = {};
    NodePtr content = nullptr;
    OriginalFunc() = default;
    OriginalFunc(const std::string& name, const std::vector<int>& var_id, const NodePtr& node);
};

}  // namespace sci_calc
