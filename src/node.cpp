#include "../include/SciCalc/node.hpp"

namespace sci_calc {

Node::Node() {}

Node::Node(const Node& other) : hash(other.hash), type(other.type), id(other.id), value(other.value) {
    for (size_t i = 0; i < other.children.size(); i++) {
        children.push_back(std::make_unique<Node>(*other.children[i]));
    }
}

Node::Node(Complex val) : type(ND_NUM), value(val) {}

}  // namespace sci_calc
