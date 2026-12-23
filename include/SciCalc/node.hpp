#pragma once

#include <memory>
#include <vector>
#include "./complex.hpp"
#include "./defines.hpp"

namespace sci_calc {

struct Node;
using NodePtr = std::unique_ptr<Node>;
struct Node {
    size_t hash;
    NODE_TYPE type = ND_NUM;
    int id = 0;
    Complex value = 0.0;
    int shape[2] = {1, 1};
    std::vector<NodePtr> children;
    Node();
    Node(const Node& other);
    Node(Complex val);
    ~Node() noexcept {}
    Node(Node&&) noexcept = default;
    Node& operator=(Node&&) noexcept = default;
};

}  // namespace sci_calc
