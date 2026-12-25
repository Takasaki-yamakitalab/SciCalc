#include "../include/SciCalc/node.hpp"

namespace sci_calc {

Node::Node() {}

Node::Node(const Node& other) : hash(other.hash), type(other.type), id(other.id), value(other.value) {
    for (size_t i = 0; i < other.children.size(); i++) {
        children.push_back(std::make_unique<Node>(*other.children[i]));
    }
}

Node::Node(Complex val) : type(ND_NUM), value(val) {}

bool Node::is_number() const {
    if (this->type == ND_NUM) return true;
    if (this->type == ND_MATRIX && this->shape[0] == 1 && this->shape[1] == 1) {
        if (this->children.size()) return this->children[0]->is_number();
    }
    return false;
}
bool Node::is_zero() const {
    if (this->type == ND_NUM && this->value == 0.0) return true;
    if (this->type == ND_MATRIX) {
        for (size_t i = 0; i < this->children.size(); i++) {
            if (this->children[i]->is_zero() == false) return false;
        }
        return true;
    }
    return false;
}

}  // namespace sci_calc
